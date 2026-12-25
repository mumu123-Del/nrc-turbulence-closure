#!/usr/bin/env bash
# Round 2, end to end. Every training step is resumable: rerun to continue.
set -e
D=${DATA:-/tmp/wsr-data}; F=${FGN:-/tmp/fgn}; R=${RUNS:-/tmp/runs}
[ -f "$D/manifest.json" ] || python3 -m wsr.data --out "$D"
[ -f "$F/done" ] || python3 -m wsr.fgn --out "$F"
[ -f weights/fgn_style.pt ] || {
  python3 -m wsr.train --data "$D" --runs "$R" --name fgn_style --noise --pointwise --no-prior --no-dtr \
    --no-constrain --init weights/plain.pt --steps 1200 --lr 8e-4
  cp "$R/fgn_style/model.pt" weights/fgn_style.pt
}
python3 -m wsr.calibrate --fgn "$F" --wsr "$D" --runs "$R" --truth t0 --steps 800
python3 -m wsr.calibrate --fgn "$F" --wsr "$D" --runs "$R" --truth era5 --steps 800
python3 -m wsr.forecast release --fgn "$F" --wsr "$D"
python3 -m wsr.chain --fgn "$F" --wsr "$D"
python3 -m wsr.advanced --data "$D" --runs "$R" --stride 5
python3 -m wsr.export_fgn --fgn "$F" --wsr "$D" --app ..
