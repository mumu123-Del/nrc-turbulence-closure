#!/usr/bin/env bash
# Inference-only reproduction of the satfusion test cases on gentai (no training, nothing outside WORK).
#
#   bash remote/verify_on_gentai.sh [ssh-host]          # default host alias: gentai
#
# Needs on the calling machine: ZeroTier membership authorised for network access, and an SSH
# config entry for the host using YOUR key (never commit keys). See the private gentai-remote-config.
# The remote part has NOT been run yet: the temporary key was already revoked in this round.
set -euo pipefail
HOST=${1:-gentai}
ssh -o ConnectTimeout=20 "$HOST" bash -s <<'REMOTE'
set -euo pipefail
# the system disk is nearly full, so prefer the data disk
DATA=/media/xushibin/f8cf1139-3427-4964-b7f6-4eb912b22890
WORK=$([ -w "$DATA" ] && echo "$DATA/satfusion_verify" || echo "$HOME/satfusion_verify")
mkdir -p "$WORK" && cd "$WORK"
[ -d repo ] && git -C repo pull -q --ff-only || git clone -q --depth 1 https://github.com/mumu123-Del/nrc-turbulence-closure repo
python3 -m venv venv && . venv/bin/activate
pip install -q -r repo/satfusion/requirements.txt
cd repo/satfusion
export SATFUSION_CACHE="$WORK/cache" PYTHONPATH=.
python3 tests/test_fy4b.py
python3 -m satfusion_pipeline.verify 2>&1 | tee "$WORK/gentai_verify.log"
REMOTE
mkdir -p satfusion_results && scp "$HOST:/media/xushibin/f8cf1139-3427-4964-b7f6-4eb912b22890/satfusion_verify/gentai_verify.log" satfusion_results/ \
  || echo "copy the log from the remote work directory by hand"
