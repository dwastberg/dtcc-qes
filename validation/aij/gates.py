"""Acceptance gates for model changes on the AIJ cases (adopted 2026-12-04; CASE_D_PLAN.md section 11).

A change is judged against a control on the same probes, by a paired bootstrap over probes (each probe
keeps all its directions, so correlated directions are resampled together; 2000 resamples, fixed seed):

- Gated scores: hit rate q, correlation R and |bias| of each comparison, and on the windiest 10 % of the
  measured values the underprediction min(0, relative bias) (relative bias: simulated / measured - 1 of
  the means; over-prediction of the windiest points is not a safety harm) and the share more than 20 %
  too slow. FAC2, FB and slope are reported, not gated.
- **Harm** on a score: the 95 % interval of the change excludes zero in the harmful direction *and* the
  point change is beyond the practical margin (``MARGINS``).
- **Not resolvable**: the interval's half-width exceeds the margin; the score is reported, not gated
  (e.g. Case D's 33-point split fibre).
- Thermistor rows are judged on what a thermistor reads, H(|U|) = sqrt(|U|^2 + floor) (the AIJ thermistor
  operator, ``compare.thermistor_operator``); the mean-speed K row is reported beside it.
- **Benefit** (required for a default): over the development rows (D thermistor, E before, E after) the
  mean change of q has a 95 % interval above zero, and the mean change of |bias| is not harm.
"""

from dataclasses import dataclass, replace

import numpy as np

from . import compare, metrics

MARGINS = dict(q=0.03, r=0.03, abs_bias=0.02, tail_bias=0.03, slow_share=0.05)
HARMFUL = dict(q=-1, r=-1, abs_bias=+1, tail_bias=-1, slow_share=+1)  # the sign of a harmful change
RESAMPLES = 2000
SEED = 20261204
TAIL = 90.0  # percentile of the measured values that starts the windy tail


@dataclass(frozen=True)
class Change:
    score: str
    point: float
    low: float
    high: float
    resolvable: bool
    harm: bool


def instrument_view(comparison):
    """The comparison as its instrument reads it: thermistor K rows through H(|U|); others unchanged."""
    if comparison.instrument != "thermistor" or comparison.quantity != "K":
        return comparison
    floor = compare.thermistor_operator()["floor"]
    return replace(comparison, simulated=compare.through_thermistor(comparison.simulated, floor),
                   quantity="K_instrument", name=comparison.name + "_instrument")


def _valid(base, candidate):
    return np.isfinite(base.measured) & np.isfinite(base.simulated) & np.isfinite(candidate.simulated)


def _q(s, m, v, options):
    return metrics.hit_rate(s[v], m[v], w=options.get("w", metrics.W))


def _r(s, m, v, options):
    return metrics.pearson(s[v], m[v])


def _abs_bias(s, m, v, options):
    return abs(float(np.mean(s[v] - m[v])))


def _tail(s, m, v):
    mm, ss = m[v], s[v]
    windy = mm >= np.percentile(mm, TAIL)
    return ss[windy].mean() / mm[windy].mean() - 1.0, float(np.mean(ss[windy] < 0.8 * mm[windy]))


def _tail_bias(s, m, v, options):
    return min(0.0, _tail(s, m, v)[0])  # underprediction only


def _slow_share(s, m, v, options):
    return _tail(s, m, v)[1]


STATISTICS = dict(q=_q, r=_r, abs_bias=_abs_bias, tail_bias=_tail_bias, slow_share=_slow_share)


def _judge(score, point, samples):
    low, high = np.percentile(samples, [2.5, 97.5])
    margin, sign = MARGINS[score], HARMFUL[score]
    resolvable = (high - low) / 2 <= margin
    beyond = sign * point > margin
    excludes = low > 0 if sign > 0 else high < 0
    return Change(score, float(point), float(low), float(high), bool(resolvable),
                  bool(resolvable and beyond and excludes))


def paired_changes(base, candidate, scores=("q", "r", "abs_bias"), resamples=RESAMPLES, seed=SEED):
    """{score: Change} of candidate against base on the same probes (point, direction arrays)."""
    if base.name.split("_instrument")[0] != candidate.name.split("_instrument")[0] or not np.array_equal(base.ids, candidate.ids):
        raise ValueError(f"Unmatched comparisons {base.name} and {candidate.name}")
    valid = _valid(base, candidate)
    rng = np.random.default_rng(seed)
    points = base.measured.shape[0]
    options = base.options
    point = {s: STATISTICS[s](candidate.simulated, candidate.measured, valid, options)
                - STATISTICS[s](base.simulated, base.measured, valid, options) for s in scores}
    samples = {s: np.empty(resamples) for s in scores}
    for n in range(resamples):
        rows = rng.integers(0, points, points)
        b_s, c_s, m, v = base.simulated[rows], candidate.simulated[rows], base.measured[rows], valid[rows]
        for s in scores:
            samples[s][n] = STATISTICS[s](c_s, m, v, options) - STATISTICS[s](b_s, m, v, options)
    return {s: _judge(s, point[s], samples[s]) for s in scores}


def benefit(pairs, resamples=RESAMPLES, seed=SEED):
    """Mean change of q and of |bias| over development (base, candidate) pairs, resampled jointly per pair."""
    rng = np.random.default_rng(seed)
    q_samples, b_samples = np.zeros(resamples), np.zeros(resamples)
    q_point = b_point = 0.0
    for base, candidate in pairs:
        valid = _valid(base, candidate)
        options = base.options
        q_point += _q(candidate.simulated, base.measured, valid, options) - _q(base.simulated, base.measured, valid, options)
        b_point += _abs_bias(candidate.simulated, base.measured, valid, options) - _abs_bias(base.simulated, base.measured, valid, options)
        points = base.measured.shape[0]
        for n in range(resamples):
            rows = rng.integers(0, points, points)
            m, v = base.measured[rows], valid[rows]
            q_samples[n] += _q(candidate.simulated[rows], m, v, options) - _q(base.simulated[rows], m, v, options)
            b_samples[n] += _abs_bias(candidate.simulated[rows], m, v, options) - _abs_bias(base.simulated[rows], m, v, options)
    count = len(pairs)
    q = _judge("q", q_point / count, q_samples / count)
    bias = _judge("abs_bias", b_point / count, b_samples / count)
    improves = q.low > 0
    return dict(q=q, abs_bias=bias, passes=bool(improves and not bias.harm))


def significant(change: Change) -> bool:
    """The interval excludes zero in the harmful direction and the point is beyond the margin, whether or not
    the score is resolvable (reported beside the harms, not gated)."""
    sign = HARMFUL[change.score]
    return bool(sign * change.point > MARGINS[change.score] and (change.low > 0 if sign > 0 else change.high < 0))


def describe(change: Change) -> str:
    state = "HARM" if change.harm else ("n/r" if not change.resolvable else "ok")
    return f"{change.point:+.3f} [{change.low:+.3f},{change.high:+.3f}] {state}"
