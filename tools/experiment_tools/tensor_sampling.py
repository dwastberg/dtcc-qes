"""Coverage-preserving stress-capture sampling and fixed-population scores."""
import numpy as np
from dtcc_qes._statistics import _stress_validity
from .stencil import stencil


def sample_tensors(raw,trace,samples,points):
    axes=[samples[k].astype(float)+samples['origin'][i] for i,k in enumerate('xyz')]
    s=stencil(dict(axes=axes,solid=np.zeros(tuple(len(a) for a in axes[::-1]),bool)),points)
    lookup={tuple(c):i for i,c in enumerate(trace['tensor_cells'])}
    computed=trace['tensor_found'].all(axis=0);source_valid=_stress_validity(raw)[0]
    values=np.full((len(points),6),np.nan);valid=np.zeros(len(points),bool);covered=valid.copy();bad_weight=np.zeros(len(points))
    for q,(indices,weights,inside) in enumerate(zip(s['indices'],s['weights'],s['supported'],strict=True)):
        take=weights>0;cells=indices[take,::-1]
        if not inside or any(tuple(c) not in lookup for c in cells):continue
        at=np.array([lookup[tuple(c)] for c in cells]);w=weights[take]
        if not computed[at].all():continue
        covered[q]=True;values[q]=np.sum(raw[at].astype(float)*w[:,None],axis=0)
        bad_weight[q]=w[~source_valid[at]].sum()
        valid[q]=bool(source_valid[at].all() and _stress_validity(values[q:q+1])[0][0])
    return dict(stress=values,valid=valid,covered=covered,invalid_source_weight=bad_weight,
                interpolant_valid=_stress_validity(values)[0])


def score(values,measured,population):
    at=np.asarray(population,bool);values=np.asarray(values,float);measured=np.asarray(measured,float)
    missing=at&~np.isfinite(values)
    if missing.any():return dict(count=int(at.sum()),complete=False,missing_indices=np.flatnonzero(missing))
    a,b=values[at],measured[at];err=a-b
    correlation=float(np.corrcoef(a,b)[0,1]) if len(a)>2 and np.std(a)>0 and np.std(b)>0 else None
    return dict(count=int(at.sum()),complete=True,rmse=float(np.sqrt(np.mean(err*err))),
        mae=float(np.mean(np.abs(err))),bias=float(np.mean(err)),correlation=correlation)


def interpolate(raw,trace,points,axes):
    """Positive-weight component interpolation; never fill missing/invalid sources."""
    support=stencil(dict(axes=axes,solid=np.zeros(tuple(len(a) for a in axes[::-1]),bool)),points)
    lookup={tuple(c):i for i,c in enumerate(trace['tensor_cells'])}
    tensors=np.full((len(points),6),np.nan);valid=np.zeros(len(points),bool);covered=np.zeros(len(points),bool)
    cell_valid=_stress_validity(raw)[0];computed=np.all(trace['tensor_found'].astype(bool),axis=0)
    for i,(at,weights) in enumerate(zip(support['indices'],support['weights'])):
        take=weights>0
        if not support['supported'][i]:continue
        indices=np.array([lookup[tuple(c)] for c in at[take,::-1]])
        if not computed[indices].all():continue
        covered[i]=True;tensors[i]=np.sum(raw[indices].astype(float)*weights[take,None],axis=0)
        valid[i]=cell_valid[indices].all() and _stress_validity(tensors[i:i+1])[0][0]
    return tensors,valid,covered
