"""Sequential isolated workers with whole-answer deadlines and RSS supervision."""
import json
import faulthandler
import os
from pathlib import Path
import selectors
import subprocess
import signal
import time

PREFIX = "__QES_EVENT__ "
_configured_pid = None
_trace_file = None


def event(kind,**values):
    print(PREFIX+json.dumps(dict(kind=kind,**values)),flush=True)


def configure_worker_diagnostics():
    """Register only in opted-in workers; keep the traceback fd alive."""
    global _configured_pid, _trace_file
    path=os.environ.get("QES_TRACEBACK_PATH")
    if not path or _configured_pid==os.getpid():
        return
    _trace_file=open(path,"a")
    faulthandler.enable(file=_trace_file,all_threads=True)
    if hasattr(signal,"SIGUSR1"):
        faulthandler.register(signal.SIGUSR1,file=_trace_file,all_threads=True)
        _configured_pid=os.getpid()
        event("diagnostics_ready",pid=os.getpid())


def run_worker(command,log_path,*,deadline=60.,rss_limit=2*2**30,reference_deadline=None):
    """Imports and input loading count toward the first answer deadline.

    A begin event cannot extend an active answer's deadline. Only completion
    starts a new interval. Stderr is persisted even if a native worker is killed.
    """
    log_path=Path(log_path)
    log_path.parent.mkdir(parents=True,exist_ok=True)
    started=time.perf_counter()
    wall_started=time.time()
    events=[]
    progress_path=log_path.with_suffix(".progress.jsonl")
    traceback_path=log_path.with_suffix(".traceback.log")
    traceback_path.write_text("")
    status_path=log_path.with_suffix(".diagnostic.json")
    last_progress=None
    progress_records=0
    diagnostic_ready=False
    diagnostic_errors=[]
    with log_path.open("w") as errors, progress_path.open("w") as progress_log:
        process=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=errors,
            env=dict(os.environ,QES_EXPERIMENT_PROGRESS="0",QES_NATIVE_PROGRESS="1",
                     QES_TRACEBACK_PATH=str(traceback_path.resolve())),bufsize=0)
        selector=selectors.DefaultSelector()
        selector.register(process.stdout,selectors.EVENT_READ)
        expires=started+deadline
        interval_started=started
        active=False
        buffer=b""
        first_answer=None
        peak=0
        next_memory=started
        reason=None
        termination_seconds=0.

        def consume(chunk):
            nonlocal buffer,active,expires,interval_started,first_answer
            nonlocal last_progress,progress_records,diagnostic_ready
            buffer+=chunk
            while b"\n" in buffer:
                line,buffer=buffer.split(b"\n",1)
                line=line.decode(errors="replace")
                if not line.startswith(PREFIX):
                    if line:
                        print(line,flush=True)
                    continue
                item=json.loads(line[len(PREFIX):])
                item["parent_elapsed_seconds"]=time.perf_counter()-started
                item["wall_time"]=time.time()
                if item["kind"]=="progress":
                    last_progress=item
                    progress_records+=1
                    progress_log.write(json.dumps(item)+"\n")
                    progress_log.flush()
                    continue  # Observations never extend an answer deadline.
                if item["kind"]=="diagnostics_ready":
                    diagnostic_ready=item.get("pid")==process.pid
                    continue
                if item["kind"]=="diagnostic_error":
                    diagnostic_errors.append(item)
                    continue
                events.append(item)
                if item["kind"]=="begin":
                    if active:
                        raise ValueError("Worker began another answer before completing the previous answer")
                    active=True
                    cap=reference_deadline if item.get("role")=="offline_reference" and reference_deadline is not None else deadline
                    expires=interval_started+cap
                elif item["kind"]=="done":
                    active=False
                    if first_answer is None:
                        first_answer=item.get("completed_at",time.perf_counter())-started
                    interval_started=time.perf_counter()
                    expires=interval_started+deadline
                    print(item.get("label","answer")+f": {item.get('seconds',0):.2f} s",flush=True)

        def terminate():
            nonlocal termination_seconds
            begin=time.perf_counter()
            if process.poll() is None and diagnostic_ready:
                try:
                    process.send_signal(signal.SIGUSR1)
                    # A fixed diagnostic grace interval, after the failed answer.
                    # The child cannot earn a pass by completing in this interval.
                    for _ in range(2):
                        for key,_ in selector.select(.05):
                            consume(os.read(key.fileobj.fileno(),65536))
                except ProcessLookupError:
                    pass
            if process.poll() is None:
                process.kill()
            process.wait()
            termination_seconds+=time.perf_counter()-begin

        try:
            while process.poll() is None:
                now=time.perf_counter()
                if now>expires:
                    reason="timeout"
                    break
                if now>=next_memory:
                    memory=subprocess.run(["ps","-o","rss=","-p",str(process.pid)],capture_output=True,text=True)
                    if memory.stdout.strip():
                        peak=max(peak,int(memory.stdout.strip())*1024)
                    next_memory=now+1.
                    if peak>rss_limit:
                        reason="rss_limit"
                        break
                for key,_ in selector.select(.2):
                    consume(os.read(key.fileobj.fileno(),65536))
            if reason is not None:
                terminate()
            process.wait()
        except BaseException as error:
            reason="interrupted" if isinstance(error,KeyboardInterrupt) else "supervisor_error"
            raise
        finally:
            if process.poll() is None:
                terminate()
            # Drain final ready/done/progress records after process exit.
            while selector.select(0):
                chunk=os.read(process.stdout.fileno(),65536)
                if not chunk:
                    break
                consume(chunk)
            status=dict(status=reason or ("completed" if process.returncode==0 else "failed"),
                complete=reason is None and process.returncode==0,returncode=process.returncode,
                wall_seconds=time.perf_counter()-started,wall_clock_seconds=time.time()-wall_started,
                launch_to_first_answer_seconds=first_answer,
                sampled_peak_rss_bytes=peak,rss_limit_bytes=rss_limit,deadline_seconds=deadline,
                offline_reference_deadline_seconds=reference_deadline,events=events,stderr_path=str(log_path),
                last_progress=last_progress,progress_records=progress_records,progress_path=str(progress_path),
                traceback_path=str(traceback_path),diagnostic_path=str(status_path),
                diagnostic_errors=diagnostic_errors,termination_diagnostic_seconds=termination_seconds)
            status["clock_gap_seconds"]=status["wall_clock_seconds"]-status["wall_seconds"]
            status_path.write_text(json.dumps(status,indent=2)+"\n")
            selector.close()
            process.stdout.close()
    return status
