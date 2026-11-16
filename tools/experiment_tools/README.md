# Reusable experiment tools

This package contains development utilities extracted from completed studies.
It imports no local `experiments/` modules and reads no saved campaign outputs.
Its unit tests live in `tests/experiment_tools/`. The package and tests remain
available if the local experiment archive is removed.

| Module | Reusable capability |
|---|---|
| `evidence` | Deterministic JSON, dataclass/NumPy normalization, content hashes and atomic writes |
| `campaign` | Atomic stage reservation, predecessor checks and immutable result journals; callers supply phase ordering, limits and identities |
| `deadline` | One child-process answer with a deadline and preserved stdout/stderr, without an RSS rejection policy |
| `workers`, `observation` | Sequential answer events, process RSS supervision, native progress observations and failure diagnostics |
| `statistics` | Scalar/vector scores, grouped bootstrap intervals, paired comparisons, shrinkage comparators and sign errors |
| `speed` | Mean speed of an isotropic Gaussian velocity distribution |
| `planes` | Masked Gaussian filtering and bilinear sampling of uniform x/y planes for post-processing diagnostics |
| `covariance` | Symmetric-tensor conversion, rotations, anisotropy transforms and spectral bounding |
| `stencil`, `tensor_sampling` | Cell-centred interpolation support, captured tensor sampling, contributor validity and fixed-population scores |
| `stage_sampling` | Exact contributors for the canonical AIJ sampler and checks of captured native stages |
| `fields`, `flux` | Array hashes, field/probe differences, MAC-grid mass checks and dimensionless boundary-flux comparisons |
| `regression` | Exact QES record/plane comparisons, exclusive attempt directories and configurable repeated timing/memory comparisons |
| `stopping` | Offline replay of recorded QES velocity stopping histories |

Use these as libraries from the repository root:

```python
from tools.experiment_tools.evidence import digest, write_json
from tools.experiment_tools.statistics import paired
from tools.experiment_tools.regression import performance

identity = digest({"settings": {"resolution": 2.0}, "source": "my-source-hash"})
write_json("my-output/identity.json", {"identity": identity})

# Arrays have shape (probe, direction); groups labels spatial probe groups.
# delta = paired(candidate, parent, measured, groups, seed=42, replicates=2000)

# Each pair has key, repetition, case, parent/current seconds and parent/current RSS.
# result = performance(pairs, expected_conditions=12, repetitions=3,
#                      deadlines={"coarse": 30., "fine": 120.},
#                      memory_limit_bytes=4 * 2**30)
```

The numerical modules require NumPy. `speed` and `planes` additionally require
SciPy, and their tests skip explicitly if it is unavailable. Stage sampling
and stress validity use the installed dtcc-qes package. Stage sampling also
uses the tracked `validation/aij` sampler; no reference spreadsheets are read.
RSS supervision uses the host `ps` command and needs permission to inspect
the child process.

```sh
uv run --group validate pytest tests/experiment_tools -q
```

Each caller owns its experimental design and acceptance policy. The bootstrap
defaults preserve the original scoring settings, but seeds, replicate counts,
matrix sizes, deadlines and performance limits can be specified per study.
Record comparisons default to the QES/AIJ schema; `record_fields` and
`provenance_fields` select another experiment's record and input identities.
MAC-grid mass diagnostics retain their documented original thresholds in the
`passed` flag; inspect the individual quantities when defining another gate.
Plane filtering is diagnostic post-processing and does not replace canonical
probe sampling. Extracting these utilities does not qualify experimental
physics models or change solver defaults.

Study-specific hypotheses, AIJ campaign matrices, development/test splits,
variant caches, numerical prototypes, protocols, reports and recorded runs
remain under the ignored local `experiments/` directory. Small compatibility
imports there preserve existing live entry points. Captured source archives
and evidence are unchanged; a newly launched campaign must record the current
tool sources in its identity.
