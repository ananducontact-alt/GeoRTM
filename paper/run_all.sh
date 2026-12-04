#!/usr/bin/env bash
# Regenerates every result used in the manuscript (about 2-3 h on two cores).
# Usage: bash paper/run_all.sh [n_parallel]
set -e
cd "$(dirname "$0")/.."
NP=${1:-2}
mkdir -p paper/results paper/logs
# long convergence runs first, then the rest of the column runs
python paper/run_experiments.py --list | awk '/N400/{print; next} {rest[++n]=$0} END{for(i=1;i<=n;i++) print rest[i]}' \
  | xargs -P "$NP" -I{} sh -c 'python paper/run_experiments.py {} > paper/logs/{}.log 2>&1 || echo FAILED {}'
python paper/oman_pilot.py > paper/logs/oman.log 2>&1
python paper/gsa_morris.py 10 "$NP" > paper/logs/gsa.log 2>&1
python paper/damkohler.py "$NP" > paper/logs/damkohler.log 2>&1
for v in v1_tracer v2_decay_splitting v4_engesgaard_kipp v5_performance; do
  python paper/verification/$v.py > paper/logs/$v.log 2>&1
done
python paper/verification/v3_phreeqc_transport.py 0.1 > paper/logs/v3_0.1.log 2>&1
python paper/verification/v3_phreeqc_transport.py 0.01 > paper/logs/v3_0.01.log 2>&1
echo ALL DONE > paper/logs/ALL_DONE
