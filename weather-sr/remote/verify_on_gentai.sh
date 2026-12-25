#!/usr/bin/env bash
# Inference-only verification on gentai (restricted `run` key). No training happens there.
#
#   bash remote/verify_on_gentai.sh /path/to/stations.npz [path/to/id_gentai_calc]
#
# Needs: this machine authorised in the ZeroTier network, and stations.npz built locally
# with `python -m wsr.st_data --out DIR`.  Never copy the private key into this repository.
set -euo pipefail
DATA=${1:?path to stations.npz}
KEY=${2:-$HOME/.ssh/id_gentai_calc}
HOST=${GENTAI_HOST:-xushibin@10.111.183.235}
HERE=$(cd "$(dirname "$0")/.." && pwd)
SSH=(ssh -i "$KEY" -o IdentitiesOnly=yes -o StrictHostKeyChecking=accept-new -o ConnectTimeout=20 "$HOST")

"${SSH[@]}" 'run mkdir -p daoceq'
tar -C "$HERE" -czf - wsr weights/assim results/assim_main.json | "${SSH[@]}" 'run tar -C daoceq -xzf -'
"${SSH[@]}" 'run cat > daoceq/stations.npz' < "$DATA"
"${SSH[@]}" 'run cd daoceq && python3 -m wsr.verify_assim --data stations.npz' | tee "$HERE/results/gentai_verify.log"
