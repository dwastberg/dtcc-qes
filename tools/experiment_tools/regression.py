"""Exact record/array comparisons and configurable repeated timing gates."""
from pathlib import Path


def claim_attempt(folder):
    try:folder.mkdir(parents=True,exist_ok=False)
    except FileExistsError as error:
        raise RuntimeError(f'Preserve the incomplete/live attempt in {folder}; choose a fresh campaign') from error


def equal_values(a,b):
    import numpy as np
    if isinstance(a,dict) or isinstance(b,dict):
        return isinstance(a,dict) and isinstance(b,dict) and set(a)==set(b) and all(equal_values(a[k],b[k]) for k in a)
    if isinstance(a,(list,tuple)) or isinstance(b,(list,tuple)):
        try:return bool(np.array_equal(np.asarray(a,dtype=float),np.asarray(b,dtype=float),equal_nan=True))
        except (ValueError,TypeError):return a==b
    return a==b or (isinstance(a,float) and isinstance(b,float) and np.isnan(a) and np.isnan(b))


def accuracy(current,parent,current_plane,parent_plane, *,
             record_fields=('spec','grid','profile','probes','diagnostics'), provenance_fields=None):
    """Compare records and NPZ planes exactly; callers may supply their own schema.

    Defaults retain the QES/AIJ record contract. provenance_fields maps report
    check names to input provenance keys, for example {'source': 'source_hash'}.
    """
    import numpy as np
    if provenance_fields is None:
        provenance_fields={'input_city':'city_digest','measurement_file':'xls_sha256'}
    checks={k:equal_values(current[k],parent[k]) for k in record_fields}
    with np.load(current_plane) as a,np.load(parent_plane) as b:
        checks['plane_fields']=set(a.files)==set(b.files) and all(np.array_equal(a[k],b[k],equal_nan=True) for k in a.files)
    checks.update({name:equal_values(current['provenance'][key],parent['provenance'][key])
                   for name,key in provenance_fields.items()})
    return dict(passed=all(checks.values()),checks=checks)


def performance(pairs, *, expected_conditions, repetitions, median_limit=1.05,
                p95_limit=1.10, rss_ratio_limit=1.10, memory_limit_bytes=None,
                deadlines=None, seed=20261104, bootstrap_samples=2000,
                scope="Matched repeated workflows with caller-supplied acceptance limits"):
    """Compare paired workflows; missing conditions/repetitions fail assessment.

    Each row carries key, repetition, case, parent/current seconds and RSS.
    Optional deadlines maps caller-defined case labels to maximum seconds.
    """
    import numpy as np
    from collections import defaultdict
    if expected_conditions < 1 or repetitions < 1 or bootstrap_samples < 1:
        raise ValueError("Positive condition, repetition and bootstrap counts are required")
    grouped=defaultdict(list)
    for row in pairs:grouped[row['key']].append(row)
    if (len(grouped)!=expected_conditions or any(len(v)!=repetitions for v in grouped.values())
            or any({r['repetition'] for r in rows} != set(range(repetitions)) for rows in grouped.values())):
        return dict(assessed=False,passed=False,reason=f'{repetitions} paired repetitions on all {expected_conditions} conditions required')
    ratios={key:float(np.median([r['current_seconds'] for r in rows])/np.median([r['parent_seconds'] for r in rows]))
        for key,rows in grouped.items()}
    all_ratios=np.array([r['current_seconds']/r['parent_seconds'] for r in pairs])
    values=np.array(list(ratios.values()));rng=np.random.default_rng(seed)
    bootstrap=np.median(rng.choice(values,size=(bootstrap_samples,len(values)),replace=True),axis=1)
    interval=np.percentile(bootstrap,[2.5,97.5])
    rss=max(r['current_rss']/r['parent_rss'] for r in pairs)
    checks=dict(condition_medians=bool(values.max()<=median_limit),
        pooled_median=bool(np.median(all_ratios)<=median_limit),upper_interval=bool(interval[1]<=median_limit),
        p95_paired_ratio=bool(np.percentile(all_ratios,95)<=p95_limit),peak_memory_ratio=rss<=rss_ratio_limit,
        absolute_memory=memory_limit_bytes is None or all(r['current_rss']<=memory_limit_bytes for r in pairs),
        answer_deadlines=deadlines is None or all(r['current_seconds']<=deadlines.get(r['case'],0.) for r in pairs))
    return dict(assessed=True,passed=all(checks.values()),checks=checks,condition_median_ratios=ratios,
        paired_ratio_median=float(np.median(all_ratios)),paired_ratio_p95=float(np.percentile(all_ratios,95)),
        paired_ratio_max=float(all_ratios.max()),median_ratio_95_interval=interval,
        maximum_peak_memory_ratio=rss,
        scope=scope)
