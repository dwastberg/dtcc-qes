"""One table over every completed variant: summarize.py [tags...] -> out/summary.md"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import evaluate  # noqa: E402

LABELS = {
    "kl": "local drag C_D 2.0 (predeclared)", "app": "approach drag C_D 1.2", "fit_local": "local, profile-fit stress",
    "fit_app": "approach, profile-fit stress", "app_cd10": "approach C_D 1.0", "app_cd14": "approach C_D 1.4",
    "app_k05": "approach kernel 5 m", "app_k20": "approach kernel 20 m", "app_m05": "approach mixing x0.5",
    "app_m20": "approach mixing x2", "kl_cd12": "local C_D 1.2", "kl_cd30": "local C_D 3.0",
}


def complete(tag, cases):
    n = {"D": 3, "E": 32, "C": 9}
    return all(len(list((HERE / "out" / tag).glob(f"{c}_*.npz"))) >= n[c] for c in cases)


def main(tags):
    rows = []
    for tag in tags:
        cases = "CDE" if complete(tag, "CDE") else "DE"
        if not complete(tag, "DE"):
            continue
        r = evaluate.evaluate(tag, cases, quiet=True)
        (HERE / "out" / tag / "scores.json").write_text(json.dumps(r, indent=1))
        for v in ("qes", "matched", "matched_s"):
            if v == "qes" and rows:
                continue
            c1 = r.get(f"C-1H-{v}")
            rows.append([("dtcc-qes (parent)" if v == "qes" else f"{LABELS.get(tag, tag)}, {v}"),
                         f"{r[f'E-before-{v}']['q']:.2f} / {r[f'E-before-{v}']['bias']:+.2f} / {r[f'E-before-{v}']['R']:.2f}",
                         f"{r[f'E-after-{v}']['q']:.2f} / {r[f'E-after-{v}']['bias']:+.2f} / {r[f'E-after-{v}']['R']:.2f}",
                         f"{r[f'D-{v}']['q']:.2f} / {r[f'D-{v}']['bias']:+.2f} / {r[f'D-{v}']['R']:.2f}",
                         " ".join(f"{x:.2f}" for x in r[f"D-direction-{v}"]["mean"]),
                         f"{r[f'E-change-{v}']['near']:+.2f}",
                         "–" if c1 is None else f"{c1['q']:.2f} / {c1['bias']:+.2f} / {c1['R']:.2f}",
                         "–" if c1 is None else f"{r[f'C-change-{v}']['near']:+.2f}"])
    head = ["variant", "E-before q / bias / R", "E-after q / bias / R", "D thermistor q / bias / R",
            "D mean by angle (meas. 0.40 0.46 0.50)", "E tower ΔK (meas. +0.33)", "C 1H q / bias / R (held out)",
            "C 2H−1H ΔK (meas. +0.18)"]
    text = "| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n"
    text += "\n".join("| " + " | ".join(r) + " |" for r in rows) + "\n"
    (HERE / "out" / "summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main(sys.argv[1:] or list(LABELS))
