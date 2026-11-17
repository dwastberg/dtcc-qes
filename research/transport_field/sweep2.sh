#!/bin/sh
# The profile-fit approach stress (input consistency, R11), both drag forms, all cases; after sweep.sh.
cd "$(dirname "$0")/../.."
# (started in parallel with sweep.sh)
run() { uv run --frozen --no-sync python research/transport_field/batch.py "$@" >> research/transport_field/out/sweep2.log 2>&1; echo "finished $1 $2" >> research/transport_field/out/sweep2.log; }
run fit_local CDE stress=fit
run fit_app CDE stress=fit drag_model=approach
echo ALLDONE >> research/transport_field/out/sweep2.log
