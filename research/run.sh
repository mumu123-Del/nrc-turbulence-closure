#!/usr/bin/env bash
# Reproduces every certificate in research/results/.  Usage: bash research/run.sh [quick|big]
set -u
cd "$(dirname "$0")"
g++ -O3 -march=native -fopenmp -ffp-contract=off certify.cpp -o certify || exit 1
run() { name=$1; shift; ./certify "$@" --out "results/$name.json" >/dev/null; echo "$name exit=$?"; }
if [ "${1:-quick}" = quick ]; then
  run abc-A3     --ic abc --amp 3  --N 3  --h 0.005
  run tg-A3      --ic tg  --amp 3  --N 7  --h 0.005
  run tg-A6      --ic tg  --amp 6  --N 15 --h 0.002
  run tg-A8      --ic tg  --amp 8  --N 15 --h 0.002
  run tg-A10     --ic tg  --amp 10 --N 15 --h 0.002
  run tg-A11     --ic tg  --amp 11 --N 15 --h 0.002
  run tg-A12     --ic tg  --amp 12 --N 15 --h 0.002
  run tg-A13     --ic tg  --amp 13 --N 15 --h 0.002
  run rand1-A6   --ic rand --seed 1 --amp 6 --N 15 --h 0.002
  run rand2-A6   --ic rand --seed 2 --amp 6 --N 15 --h 0.002
  run rand3-A6   --ic rand --seed 3 --amp 6 --N 15 --h 0.002
  run rand1-A9   --ic rand --seed 1 --amp 9 --N 15 --h 0.002
  run tg-A30-fail --ic tg --amp 30 --N 15 --h 0.001
else
  run tg-A12-N31 --ic tg --amp 12 --N 31 --M 8 --h 0.0007
fi
