#!/usr/bin/env bash
# Reproduces every reported run (4 CPU cores, two jobs in parallel).
set -e
D=${DATA:-/tmp/wsr-data}; S=${STEPS:-3000}; E=${ENS_STEPS:-1200}
mkdir -p runs
run() { python3 -m wsr.train --data "$D" --threads 2 --name "$@" > "runs/$1.out" 2>&1; }
run full --steps $S & run cons_dtr --steps $S --no-prior & wait
run cons_prior --steps $S --no-dtr & run plain --steps $S --no-prior --no-dtr --no-constrain & wait
run cons --steps $S --no-prior --no-dtr & run ensemble --noise --init full --steps $E --lr 8e-4 & wait
run ensemble_transfer --noise --no-prior --init cons_dtr --steps $E --lr 8e-4 --threads 4
echo ALL DONE
