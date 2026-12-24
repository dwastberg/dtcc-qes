"""Research-only solve path; not part of the public API and never qualified.

The private ``_solve_experiment`` binding captures the field after each stage
for validation studies. It accepts only a legacy solver,
and its results carry the ``experiment`` record and a separate physical model
identity so they cannot be mistaken for ordinary ``wind.run`` output.
"""

PHYSICAL_MODEL_IDENTITY = "research-capture-v1"


def solve(runner, condition, native_solver, solver, settings):
    if solver.mode != "legacy":
        raise ValueError("Research settings require an unqualified legacy solver")
    return runner._solve_experiment(condition, native_solver, **settings)


def annotate(metadata, native):
    metadata["experiment"] = native["experiment"]
    metadata["physical_model_identity"] = PHYSICAL_MODEL_IDENTITY
