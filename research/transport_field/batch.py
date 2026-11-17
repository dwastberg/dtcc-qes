"""Solve cached runs in parallel: batch.py <tag> <case letters> [key=value ...]"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))


def one(args):
    name, tag, overrides = args
    import run_one
    if (HERE / "out" / tag / f"{name}.npz").exists():
        return name, None
    res, arrays = run_one.run(name, tag=tag, **overrides)
    return name, (round(res["seconds"], 1), len(res["history"]), round(res["history"][-1]["change"], 4))


if __name__ == "__main__":
    import transport as T
    tag, cases = sys.argv[1], sys.argv[2]
    overrides = {}
    for item in sys.argv[3:]:
        key, value = item.split("=")
        overrides[key] = value if key in ("drag_model", "stress") else float(value) if key == "drag_coefficient" else type(getattr(T.Params(), key))(float(value))
    names = sorted(p.stem for p in (HERE / "cache").glob("*.npz") if p.stem[0] in cases)
    with ProcessPoolExecutor(max_workers=3) as pool:
        for name, info in pool.map(one, [(n, tag, overrides) for n in names]):
            print(name, info, flush=True)
