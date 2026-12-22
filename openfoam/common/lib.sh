# shellcheck shell=bash
# Shared driver for the dtcc-qes OpenFOAM reference cases. Sourced by each case's run_simulation.sh,
# which sets CASE_DIR before sourcing and then calls `main "$@"`.
#
# Pipeline per run: build (python3 ofcase.py) -> checkMesh -> [decomposePar] -> simpleFoam (with the
# wall-clock budget monitor) -> post-processing (simpleFoam -postProcess) -> [reconstructPar] -> export.
# At exit, success or not, everything worth keeping is packed into ONE file under SAVE_THIS/.

COMMON="$(cd "$CASE_DIR/../common" && pwd)"
CASE_JSON="$CASE_DIR/case.json"
CASE_ID="$(basename "$CASE_DIR")"
RUNS_DIR="$CASE_DIR/runs"
RESULTS_DIR="$CASE_DIR/results"
SAVE_DIR="$CASE_DIR/SAVE_THIS"
MPIRUN="${MPIRUN:-mpirun}"
MPI_ARGS="${MPI_ARGS:-}"
# Stop hwloc (used by Open MPI) probing the X display for GPUs: with DISPLAY set but no X access it prints
# "Authorization required, but no authorization protocol specified" at every launch.
export HWLOC_COMPONENTS="${HWLOC_COMPONENTS:--gl}"
SMOKE=0
NP=""
BUDGET_HOURS=""
ONLY_RUNS=""
CLEAN=0
PACKAGED=0
FAILED_RUNS=()
CHILD_PIDS=()

usage() {
    cat <<EOF
Usage: ./run_simulation.sh [options]

  --smoke              Tiny meshes and ~40 iterations: checks OpenFOAM, MPI, python3 and every dictionary
                       in a few minutes. Run this first on a new machine.
  --np N               MPI ranks for the 3D runs (default: the number of physical cores, which is what
                       Open MPI allows without --oversubscribe). 2D runs are serial and run N at a time.
  --budget-hours H     Wall-clock budget of each solver run (default from case.json). The iteration count
                       is lowered automatically if a run would overrun it.
  --runs "A B"         Only these runs (names from: python3 ../common/ofcase.py list --all case.json);
                       runs marked "default": false in case.json run only when named here.
  --clean              Delete the raw OpenFOAM run directories after a successful export.
  -h, --help           This text.

Environment: OPENFOAM_BASHRC=/path/to/etc/bashrc is sourced if simpleFoam is not on PATH.
             MPIRUN (default mpirun) and MPI_ARGS (e.g. "--oversubscribe" or "--bind-to core") tune MPI.
EOF
}

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
die() { log "ERROR: $*"; exit 1; }

is_count() { case "$1" in ''|*[!0-9]*) return 1 ;; esac; [ "$1" -gt 0 ]; }

logical_cpus() { nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1; }

physical_cores() {  # physical CPU cores: Open MPI's default slot count (one rank per core, not per hardware thread)
    local n="" logical
    if command -v lscpu >/dev/null 2>&1; then
        n="$(lscpu -p=CORE,SOCKET 2>/dev/null | grep -v '^#' | sort -u | wc -l | tr -d ' ')"
    fi
    is_count "$n" || n="$(sysctl -n hw.physicalcpu 2>/dev/null || true)"
    logical="$(logical_cpus)"
    is_count "$n" || n="$logical"
    # An affinity mask (taskset, a container cpuset) can allow fewer CPUs than the machine has.
    if is_count "$logical" && [ "$logical" -lt "$n" ]; then n="$logical"; fi
    echo "$n"
}

mpi_preflight() {  # start NP ranks of `true` once, so a bad rank count fails here and not after the mesh is built
    [ "$NP" -gt 1 ] || return 0
    local out cores
    # shellcheck disable=SC2086
    if ! out="$($MPIRUN $MPI_ARGS -np "$NP" true 2>&1)"; then
        printf '%s\n' "$out" | tail -n 25
        cores="$(physical_cores)"
        die "$MPIRUN could not start $NP ranks (output above). If it says 'not enough slots': this machine has $cores physical cores and Open MPI starts one rank per core by default; use --np $cores, or set MPI_ARGS=--oversubscribe to place more ranks than cores."
    fi
}

parse_args() {
    while [ $# -gt 0 ]; do
        case "$1" in
            --smoke) SMOKE=1 ;;
            --np) NP="$2"; shift ;;
            --budget-hours) BUDGET_HOURS="$2"; shift ;;
            --runs) ONLY_RUNS="$2"; shift ;;
            --clean) CLEAN=1 ;;
            -h|--help) usage; exit 0 ;;
            *) usage; die "unknown option $1" ;;
        esac
        shift
    done
}

json_get() {  # json_get KEY DEFAULT : top-level value from case.json
    python3 - "$CASE_JSON" "$1" "$2" <<'EOF'
import json, sys
case = json.load(open(sys.argv[1]))
print(case.get(sys.argv[2], sys.argv[3]))
EOF
}

check_environment() {
    command -v python3 >/dev/null 2>&1 || die "python3 is required (standard library only)"
    python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 8) else 1)' || die "python3 >= 3.8 is required"
    if ! command -v simpleFoam >/dev/null 2>&1; then
        if [ -n "${OPENFOAM_BASHRC:-}" ]; then
            set +eu
            # shellcheck disable=SC1090
            . "$OPENFOAM_BASHRC"
            set -eu
        fi
    fi
    command -v simpleFoam >/dev/null 2>&1 || die "OpenFOAM not found. Source its etc/bashrc first, or set OPENFOAM_BASHRC."
    local version="${WM_PROJECT_VERSION:-unknown}"
    case "$version" in
        v[0-9][0-9][0-9][0-9]*)
            local number="${version#v}"; number="${number%%[!0-9]*}"
            if [ "$number" -lt 2012 ]; then
                die "OpenFOAM $version is too old: these cases need openfoam.com v2306 or newer"
            elif [ "$number" -lt 2306 ]; then
                log "WARNING: OpenFOAM $version is older than v2306, the version these cases were written for"
            fi ;;
        *)
            die "OpenFOAM '$version' looks like the openfoam.org (Foundation) release. These cases need openfoam.com (ESI) v2306 or newer." ;;
    esac
    for tool in checkMesh decomposePar reconstructPar; do
        command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
    done
    if [ -z "$NP" ]; then
        NP="$(physical_cores)"
    fi
    is_count "$NP" || die "--np must be a positive integer, got '$NP'"
    if [ "$NP" -gt 1 ]; then
        command -v "$MPIRUN" >/dev/null 2>&1 || die "$MPIRUN not found; install MPI or use --np 1"
    fi
    mpi_preflight  # with the real runs' rank count, also in a smoke test (which then runs on 2 ranks)
    if [ "$SMOKE" -eq 1 ] && [ "$NP" -gt 2 ]; then NP=2; fi
    local free_gb
    free_gb="$(df -Pk "$CASE_DIR" | awk 'NR==2 {print int($4/1048576)}')"
    if [ "${free_gb:-0}" -lt 20 ] && [ "$SMOKE" -eq 0 ]; then
        log "WARNING: only ${free_gb} GB free in $CASE_DIR; the largest runs need about 15 GB while running"
    fi
}

write_environment() {
    mkdir -p "$RESULTS_DIR"
    {
        echo "case: $CASE_ID"
        echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
        echo "smoke: $SMOKE"
        echo "np: $NP"
        echo "budget_hours: $BUDGET_HOURS"
        echo "openfoam: ${WM_PROJECT:-?} ${WM_PROJECT_VERSION:-?} (${WM_OPTIONS:-?}) label=${WM_LABEL_SIZE:-?} precision=${WM_PRECISION_OPTION:-?}"
        echo "openfoam_dir: ${WM_PROJECT_DIR:-?}"
        echo "python3: $(python3 --version 2>&1)"
        echo "mpirun: $($MPIRUN --version 2>&1 | head -n 1 || true)"
        echo "uname: $(uname -srm)"
        echo "cpu: $( (lscpu 2>/dev/null | grep -m1 'Model name' | sed 's/Model name:[[:space:]]*//') || true)"
        echo "cores_nproc: $(nproc 2>/dev/null || echo ?)"
        echo "cores_physical: $(physical_cores)"
        echo "mpi_args: $MPI_ARGS"
        echo "memory: $( (grep -m1 MemTotal /proc/meminfo 2>/dev/null) || true)"
        echo "case_json_sha256: $(sha256sum "$CASE_JSON" 2>/dev/null | cut -d' ' -f1 || shasum -a 256 "$CASE_JSON" | cut -d' ' -f1)"
    } > "$RESULTS_DIR/environment.txt"
}

stage() {  # stage RUN_DIR NAME CMD... : run in RUN_DIR, log to logs/log.NAME, record timing
    local rdir="$1" name="$2"; shift 2
    local t0 t1 status
    t0="$(date +%s)"
    ( cd "$rdir" && "$@" ) > "$rdir/logs/log.$name" 2>&1
    status=$?
    t1="$(date +%s)"
    printf '%s\t%s\t%s\n' "$name" "$((t1 - t0))" "$status" >> "$rdir/logs/stage_times.tsv"
    return $status
}

solve() {  # solve RUN_DIR NP BUDGET_SECONDS WINDOW MIN_IT WRITE_INTERVAL
    local rdir="$1" np="$2" budget="$3" window="$4" min_it="$5" wi="$6"
    local t0 t1 pid bpid status
    t0="$(date +%s)"
    if [ "$np" -gt 1 ]; then
        # shellcheck disable=SC2086
        ( cd "$rdir" && exec $MPIRUN $MPI_ARGS -np "$np" simpleFoam -parallel ) > "$rdir/logs/log.simpleFoam" 2>&1 &
    else
        ( cd "$rdir" && exec simpleFoam ) > "$rdir/logs/log.simpleFoam" 2>&1 &
    fi
    pid=$!
    CHILD_PIDS+=("$pid")
    python3 "$COMMON/budget.py" "$rdir" "$rdir/logs/log.simpleFoam" "$pid" --budget-seconds "$budget" \
        --window "$window" --min-iterations "$min_it" --write-interval "$wi" > "$rdir/logs/log.budget" 2>&1 &
    bpid=$!
    status=0
    wait "$pid" || status=$?
    kill "$bpid" 2>/dev/null || true
    wait "$bpid" 2>/dev/null || true
    t1="$(date +%s)"
    printf '%s\t%s\t%s\n' "simpleFoam" "$((t1 - t0))" "$status" >> "$rdir/logs/stage_times.tsv"
    if [ "$status" -ne 0 ] || ! grep -q '^End' "$rdir/logs/log.simpleFoam"; then
        return 1
    fi
    return 0
}

run_one() {  # run_one RUN NP : the full pipeline for one run; never exits the script
    local run="$1" np="$2"
    local rdir="$RUNS_DIR/$run" odir="$RESULTS_DIR/$run"
    local ok=1 smoke_flag=""
    [ "$SMOKE" -eq 1 ] && smoke_flag="--smoke"
    rm -rf "$rdir" "$odir"
    mkdir -p "$rdir/logs" "$odir"
    log "[$run] build mesh and fields (np=$np)"
    if ! stage "$rdir" build python3 "$COMMON/ofcase.py" build "$CASE_JSON" "$run" "$rdir" --np "$np" $smoke_flag; then
        log "[$run] FAILED to build; see $rdir/logs/log.build"; ok=0
    fi
    if [ "$ok" -eq 1 ]; then
        stage "$rdir" checkMesh checkMesh || true
        if ! grep -q "Mesh OK." "$rdir/logs/log.checkMesh"; then
            log "[$run] FAILED checkMesh; see $rdir/logs/log.checkMesh"; ok=0
        fi
    fi
    local params window min_it wi
    params="$(python3 "$COMMON/ofcase.py" params "$CASE_JSON" "$run" $smoke_flag)"
    read -r window min_it wi <<< "$params"
    local budget_s
    budget_s="$(python3 -c "print(int(float('$BUDGET_HOURS') * 3600))")"
    if [ "$ok" -eq 1 ] && [ "$np" -gt 1 ]; then
        log "[$run] decomposePar"
        stage "$rdir" decomposePar decomposePar -force || { log "[$run] FAILED decomposePar"; ok=0; }
    fi
    if [ "$ok" -eq 1 ]; then
        log "[$run] simpleFoam on $np rank(s), budget ${BUDGET_HOURS} h (progress: tail -f $rdir/logs/log.simpleFoam)"
        if ! solve "$rdir" "$np" "$budget_s" "$window" "$min_it" "$wi"; then
            log "[$run] simpleFoam did not finish cleanly; exporting what exists. See $rdir/logs/log.simpleFoam"
            ok=0
        fi
        cp "$rdir/system/controlDict" "$rdir/system/controlDict.solved"
        cp "$rdir/system/controlDict.post" "$rdir/system/controlDict"
        log "[$run] post-processing"
        if [ "$np" -gt 1 ]; then
            # shellcheck disable=SC2086
            stage "$rdir" postProcess $MPIRUN $MPI_ARGS -np "$np" simpleFoam -postProcess -parallel -latestTime \
                || log "[$run] WARNING: post-processing failed; see logs/log.postProcess"
            stage "$rdir" reconstructPar reconstructPar -latestTime \
                || log "[$run] WARNING: reconstructPar failed; see logs/log.reconstructPar"
        else
            stage "$rdir" postProcess simpleFoam -postProcess -latestTime \
                || log "[$run] WARNING: post-processing failed; see logs/log.postProcess"
        fi
    fi
    log "[$run] export"
    stage "$rdir" export python3 "$COMMON/export.py" "$rdir" "$odir" || log "[$run] WARNING: export failed"
    mkdir -p "$odir/logs"
    cp "$rdir"/logs/* "$odir/logs/" 2>/dev/null || true
    for f in "$odir"/logs/log.simpleFoam "$odir"/logs/log.postProcess; do
        [ -f "$f" ] && gzip -f "$f"
    done
    if [ "$ok" -eq 1 ] && [ -f "$odir/summary.json" ]; then
        echo ok > "$odir/STATUS"
        log "[$run] done: $(python3 -c "import json; s=json.load(open('$odir/summary.json')); print('flags', s.get('flags'))" 2>/dev/null || true)"
        if [ "$CLEAN" -eq 1 ]; then rm -rf "$rdir"; fi
        return 0
    fi
    echo failed > "$odir/STATUS"
    log "[$run] FAILED (partial results kept in $odir)"
    return 1
}

package() {  # package TAG
    [ "$PACKAGED" -eq 1 ] && return 0
    PACKAGED=1
    mkdir -p "$SAVE_DIR" "$RESULTS_DIR"
    local tag="$1" stamp out
    stamp="$(date '+%Y%m%dT%H%M%S')"
    [ "$SMOKE" -eq 1 ] && tag="SMOKE_$tag"
    out="$SAVE_DIR/${CASE_ID}_${tag}_${stamp}.tar.gz"
    {
        for d in "$RESULTS_DIR"/*/; do
            [ -d "$d" ] || continue
            printf '%s\t%s\n' "$(basename "$d")" "$(cat "$d/STATUS" 2>/dev/null || echo incomplete)"
        done
    } > "$RESULTS_DIR/run_status.tsv"
    tar -czf "$out" -C "$CASE_DIR" "$(basename "$RESULTS_DIR")"
    local size
    size="$(du -h "$out" | cut -f1)"
    echo
    echo "======================================================================================"
    if [ "$SMOKE" -eq 1 ]; then
        echo " SMOKE TEST finished ($tag). This file is only needed if something failed:"
    else
        echo " SAVE THIS FILE and send it back for analysis ($tag):"
    fi
    echo "   $out   ($size)"
    echo " Run status: $RESULTS_DIR/run_status.tsv"
    echo " Everything else (runs/, results/) can be deleted once the file is copied."
    echo "======================================================================================"
}

kill_tree() {  # kill_tree PID : terminate a process and all its descendants
    local pid="$1" child
    for child in $(pgrep -P "$pid" 2>/dev/null); do
        kill_tree "$child"
    done
    kill "$pid" 2>/dev/null || true
}

on_exit() {
    local status=$?
    trap - INT TERM
    local pid
    for pid in "${CHILD_PIDS[@]:-}"; do
        [ -n "$pid" ] && kill_tree "$pid"
    done
    if [ "$PACKAGED" -eq 0 ]; then
        if [ "$status" -eq 0 ] && [ "${#FAILED_RUNS[@]}" -eq 0 ]; then
            package "complete"
        else
            package "INCOMPLETE"
        fi
    fi
}

main() {
    set -uo pipefail
    parse_args "$@"
    check_environment
    if [ -z "$BUDGET_HOURS" ]; then
        BUDGET_HOURS="$(json_get budget_hours 2.5)"
    fi
    trap on_exit EXIT
    trap 'log "interrupted"; exit 130' INT TERM
    rm -rf "$RESULTS_DIR"
    mkdir -p "$RUNS_DIR" "$RESULTS_DIR" "$SAVE_DIR"
    write_environment
    log "case $CASE_ID: $(json_get title '')"
    log "OpenFOAM ${WM_PROJECT_VERSION}, $NP rank(s), solver budget $BUDGET_HOURS h per run$([ "$SMOKE" -eq 1 ] && echo ', SMOKE TEST')"

    local listing run level closure iters parallel
    # Runs marked "default": false are planned only when named with --runs.
    listing="$(python3 "$COMMON/ofcase.py" list "$CASE_JSON" $([ "$SMOKE" -eq 1 ] && echo --smoke) \
        $([ -n "$ONLY_RUNS" ] && echo --all))" \
        || die "cannot read $CASE_JSON"
    local serial=() parallel_runs=()
    while read -r run level closure iters parallel; do
        [ -z "$run" ] && continue
        if [ -n "$ONLY_RUNS" ] && [[ " $ONLY_RUNS " != *" $run "* ]]; then continue; fi
        if [ "$parallel" = "False" ]; then serial+=("$run"); else parallel_runs+=("$run"); fi
        log "planned: $run (mesh $level, $closure, up to $iters iterations)"
    done <<< "$listing"
    [ $(( ${#serial[@]} + ${#parallel_runs[@]} )) -gt 0 ] || die "no runs selected"

    # Serial (2D) runs: NP at a time. Outcomes are read from each run's STATUS file afterwards.
    for run in "${serial[@]:-}"; do
        [ -z "$run" ] && continue
        run_one "$run" 1 &
        CHILD_PIDS+=("$!")
        while [ "$(jobs -rp | wc -l)" -ge "$NP" ]; do sleep 2; done
    done
    wait || true
    # Parallel (3D) runs: one after another, each on NP ranks.
    for run in "${parallel_runs[@]:-}"; do
        [ -z "$run" ] && continue
        run_one "$run" "$NP" || true
    done
    for run in "${serial[@]:-}" "${parallel_runs[@]:-}"; do
        [ -z "$run" ] && continue
        [ "$(cat "$RESULTS_DIR/$run/STATUS" 2>/dev/null)" = "ok" ] || FAILED_RUNS+=("$run")
    done

    if [ "${#FAILED_RUNS[@]}" -gt 0 ]; then
        log "runs that failed: ${FAILED_RUNS[*]}"
        package "INCOMPLETE"
        return 1
    fi
    package "complete"
    return 0
}
