#!/bin/sh
# Held-out Case C for both drag forms, then one-at-a-time sensitivity over the literature ranges (approach form).
set -e
cd "$(dirname "$0")/../.."
run() { uv run --frozen --no-sync python research/transport_field/batch.py "$@" >> research/transport_field/out/sweep.log 2>&1; echo "finished $1 $2" >> research/transport_field/out/sweep.log; }
run kl C
run app C drag_model=approach
run app_cd10 DE drag_model=approach drag_coefficient=1.0
run app_cd14 DE drag_model=approach drag_coefficient=1.4
run app_k05 DE drag_model=approach kernel=5
run app_k20 DE drag_model=approach kernel=20
run app_m05 DE drag_model=approach mixing=0.5
run app_m20 DE drag_model=approach mixing=2
run kl_cd12 DE drag_coefficient=1.2
run kl_cd30 DE drag_coefficient=3.0
echo ALLDONE >> research/transport_field/out/sweep.log
