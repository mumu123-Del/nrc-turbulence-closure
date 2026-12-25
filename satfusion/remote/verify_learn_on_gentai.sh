#!/usr/bin/env bash
# Inference-only check of the learned models on gentai.  No training; writes only under WORK.
#   bash remote/verify_learn_on_gentai.sh [ssh-host]     (default: gentai, using YOUR own key)
# Never commit private keys.  This script has not been run on gentai yet.
set -euo pipefail
HOST=${1:-gentai}
WORK=/media/xushibin/f8cf1139-3427-4964-b7f6-4eb912b22890/satfusion_verify
HERE=$(cd "$(dirname "$0")/.." && pwd)
ssh "$HOST" "mkdir -p $WORK"
tar -C "$HERE" -czf - satfusion_pipeline learn | ssh "$HOST" "tar -C $WORK -xzf -"
ssh "$HOST" "cd $WORK && python3 -m venv .venv && . .venv/bin/activate \
  && pip install -q numpy scipy h5py requests pillow && pip install -q torch --index-url https://download.pytorch.org/whl/cpu --extra-index-url https://pypi.org/simple \
  && PYTHONPATH=. SATFUSION_CACHE=$WORK/cache python -m learn.verify 4" | tee "$HERE/learn/results/gentai_verify.log"
