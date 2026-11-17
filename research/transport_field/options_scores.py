"""Scores of the shipped wake=3 / tall_buildings=1 options in the same columns as summarize.py.

Needs options_runs.py w3tb CDE wake=3 tall_buildings=1 first. options_scores.py [tag] -> stdout
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "validation"))
from evaluate import cache_name, scores, tower_site  # noqa: E402


def main(tag="w3tb"):
    from aij import tables
    from aij.conventions import C_STATES
    folder = HERE / "out" / "options" / tag
    for quantity, title in (("probe_K", "vector"), ("probe_K_scalar", "scalar_speed()")):
        E = {}
        for state in ("before", "after"):
            m = tables.load_results_e(state)
            sim = np.column_stack([np.load(folder / f"{cache_name('E', state, l)}.npz")[quantity] for l in m.labels])
            E[state] = (m.values, sim, m.xyz, scores(sim, m.values))
        site, height = tower_site()
        near = np.linalg.norm(E["after"][2][:, :2] - site, axis=1) < 0.5 * height
        tower = np.nanmean((E["after"][1] - E["before"][1])[near])
        t = tables.load_exp_t()
        simd = np.column_stack([np.load(folder / f"{cache_name('D', '-', l)}.npz")[quantity] for l in t.labels])
        d = scores(simd, t.values)
        angle = [np.nanmean(np.where(np.isfinite(t.values[:, i]), simd[:, i], np.nan)) for i in range(3)]
        C = {}
        for state in C_STATES:
            m = tables.load_results_c(state)
            columns = []
            for label in m.labels:
                data = np.load(folder / f"{cache_name('C', state, label)}.npz")
                lookup = {int(i): n for n, i in enumerate(data["probe_ids"])}
                columns.append(data[quantity][[lookup[int(i)] for i in m.ids]])
            C[state] = (m.values, np.column_stack(columns), m.xyz)
        c1 = scores(C["1H"][1], C["1H"][0])
        near_c = np.linalg.norm(C["1H"][2][:, :2], axis=1) < 15 + 10 * np.sqrt(2)
        change_c = np.nanmean((C["2H"][1] - C["1H"][1])[near_c])
        fmt = lambda s: f"{s['q']:.2f} / {s['bias']:+.2f} / {s['R']:.2f}"
        print(f"| wake=3 tall_buildings=1, {title} | {fmt(E['before'][3])} | {fmt(E['after'][3])} | {fmt(d)} | "
              f"{' '.join(f'{a:.2f}' for a in angle)} | {tower:+.2f} | {fmt(c1)} | {change_c:+.2f} |")


if __name__ == "__main__":
    main(*sys.argv[1:])
