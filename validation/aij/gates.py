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
- **Operator check** (declared 2026-12-19, docs/CASE_D45_EXCESS_DIAGNOSIS.md): the constant floor is a mean
  over 33 points (locally -0.01 to 0.19 U_H^2) and can turn near-zero mean speeds into hits. Every gated
  thermistor verdict (harm per score, and the benefit) is also taken on sqrt(|U|^2 + 2k) with the model's own
  k (the K_scalar row). Where the two disagree the verdict is **operator-dependent**: the floor verdict stays
  the gated one, and the decision is referred with both views shown.
- **Bias per direction** (declared 2026-12-20, docs/SKEWED_VORTEX_PHASE5B_RESULTS.md): |bias| is the mean
  over directions (columns) of |mean(simulated - measured)| in each direction, so an over-prediction in one
  direction no longer hides an under-prediction in another. The pooled |mean| over all directions is kept as
  ``pooled_abs_bias``; where the two views disagree on a harm or on the benefit, the verdict is
  **bias-view-dependent** and referred with both views shown (``bias_view_check``). Applies to campaigns
  from 2026-12-20; earlier verdicts stand as recorded.
"""

from dataclasses import dataclass, field, replace

import numpy as np

from . import compare, metrics

MARGINS = dict(q=0.03, r=0.03, abs_bias=0.02, pooled_abs_bias=0.02, tail_bias=0.03, slow_share=0.05)
HARMFUL = dict(q=-1, r=-1, abs_bias=+1, pooled_abs_bias=+1, tail_bias=-1, slow_share=+1)  # the sign of a harmful change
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
    """Mean over directions of |bias| in each direction (columns without a valid point are left out)."""
    if s.ndim == 1:
        return _pooled_abs_bias(s, m, v, options)
    columns = [abs(float(np.mean(s[v[:, j], j] - m[v[:, j], j]))) for j in range(s.shape[1]) if v[:, j].any()]
    return float(np.mean(columns))


def _pooled_abs_bias(s, m, v, options):
    return abs(float(np.mean(s[v] - m[v])))


def _tail(s, m, v):
    mm, ss = m[v], s[v]
    windy = mm >= np.percentile(mm, TAIL)
    return ss[windy].mean() / mm[windy].mean() - 1.0, float(np.mean(ss[windy] < 0.8 * mm[windy]))


def _tail_bias(s, m, v, options):
    return min(0.0, _tail(s, m, v)[0])  # underprediction only


def _slow_share(s, m, v, options):
    return _tail(s, m, v)[1]


STATISTICS = dict(q=_q, r=_r, abs_bias=_abs_bias, pooled_abs_bias=_pooled_abs_bias, tail_bias=_tail_bias,
                  slow_share=_slow_share)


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


def benefit(pairs, resamples=RESAMPLES, seed=SEED, bias="abs_bias"):
    """Mean change of q and of |bias| over development (base, candidate) pairs, resampled jointly per pair.
    ``bias`` names the |bias| statistic: per direction (gated) or pooled_abs_bias (the second view)."""
    _bias = STATISTICS[bias]
    rng = np.random.default_rng(seed)
    q_samples, b_samples = np.zeros(resamples), np.zeros(resamples)
    q_point = b_point = 0.0
    for base, candidate in pairs:
        valid = _valid(base, candidate)
        options = base.options
        q_point += _q(candidate.simulated, base.measured, valid, options) - _q(base.simulated, base.measured, valid, options)
        b_point += _bias(candidate.simulated, base.measured, valid, options) - _bias(base.simulated, base.measured, valid, options)
        points = base.measured.shape[0]
        for n in range(resamples):
            rows = rng.integers(0, points, points)
            m, v = base.measured[rows], valid[rows]
            q_samples[n] += _q(candidate.simulated[rows], m, v, options) - _q(base.simulated[rows], m, v, options)
            b_samples[n] += _bias(candidate.simulated[rows], m, v, options) - _bias(base.simulated[rows], m, v, options)
    count = len(pairs)
    q = _judge("q", q_point / count, q_samples / count)
    bias = _judge(bias, b_point / count, b_samples / count)
    improves = q.low > 0
    return dict(q=q, abs_bias=bias, passes=bool(improves and not bias.harm))  # key kept for callers


def significant(change: Change) -> bool:
    """The interval excludes zero in the harmful direction and the point is beyond the margin, whether or not
    the score is resolvable (reported beside the harms, not gated)."""
    sign = HARMFUL[change.score]
    return bool(sign * change.point > MARGINS[change.score] and (change.low > 0 if sign > 0 else change.high < 0))


def describe(change: Change) -> str:
    state = "HARM" if change.harm else ("n/r" if not change.resolvable else "ok")
    return f"{change.point:+.3f} [{change.low:+.3f},{change.high:+.3f}] {state}"


@dataclass(frozen=True)
class OperatorCheck:
    """Gated thermistor verdicts under the constant floor and under sqrt(|U|^2 + 2k)."""
    flips: tuple = ()  # (row, score, floor Change, turbulence Change) whose harm verdicts differ
    benefit: dict = field(default_factory=dict)  # {"floor": benefit(), "turbulence": benefit()}

    @property
    def dependent(self) -> bool:
        benefit = self.benefit
        return bool(self.flips) or (bool(benefit) and benefit["floor"]["passes"] != benefit["turbulence"]["passes"])


def operator_check(base_rows, candidate_rows, development, scores=lambda row: ("q", "r", "abs_bias"),
                   resamples=RESAMPLES, seed=SEED):
    """The operator check on {name: comparison} rows of control and candidate.

    Thermistor K rows are taken through the floor (``instrument_view``) and paired with their K_scalar rows,
    sqrt(|U|^2 + 2k). ``development`` names the K rows of the benefit; ``scores(row)`` the gated scores of a row.
    """
    flips = []
    for name, base in sorted(base_rows.items()):
        if base.instrument != "thermistor" or base.quantity != "K":
            continue
        turbulence = name + "_scalar"
        if turbulence not in base_rows:
            raise ValueError(f"Thermistor row {name} has no {turbulence} row")
        wanted = scores(base)
        floor = paired_changes(instrument_view(base), instrument_view(candidate_rows[name]), wanted, resamples, seed)
        rms = paired_changes(base_rows[turbulence], candidate_rows[turbulence], wanted, resamples, seed)
        flips += [(name, s, floor[s], rms[s]) for s in wanted if floor[s].harm != rms[s].harm]
    benefit_views = {}
    if development:
        benefit_views["floor"] = benefit([(instrument_view(base_rows[n]), instrument_view(candidate_rows[n]))
                                          for n in development], resamples, seed)
        benefit_views["turbulence"] = benefit([(base_rows[n + "_scalar"], candidate_rows[n + "_scalar"])
                                               for n in development], resamples, seed)
    return OperatorCheck(tuple(flips), benefit_views)


@dataclass(frozen=True)
class BiasViewCheck:
    """|bias| verdicts per direction (gated) and pooled over directions (second view)."""
    flips: tuple = ()  # (row, per-direction Change, pooled Change) whose harm verdicts differ
    benefit: dict = field(default_factory=dict)  # {"per_direction": benefit(), "pooled": benefit()}

    @property
    def dependent(self) -> bool:
        benefit = self.benefit
        return bool(self.flips) or (bool(benefit) and benefit["per_direction"]["passes"] != benefit["pooled"]["passes"])


def bias_view_check(pairs, development_pairs=(), resamples=RESAMPLES, seed=SEED):
    """The bias-view check on gated (name, base, candidate) rows, as judged (e.g. through ``instrument_view``),
    and on the development (base, candidate) pairs of the benefit."""
    flips = []
    for name, base, candidate in pairs:
        both = paired_changes(base, candidate, ("abs_bias", "pooled_abs_bias"), resamples, seed)
        if both["abs_bias"].harm != both["pooled_abs_bias"].harm:
            flips.append((name, both["abs_bias"], both["pooled_abs_bias"]))
    views = {}
    if development_pairs:
        views = dict(per_direction=benefit(list(development_pairs), resamples, seed),
                     pooled=benefit(list(development_pairs), resamples, seed, bias="pooled_abs_bias"))
    return BiasViewCheck(tuple(flips), views)
