#!/usr/bin/env bash
# Re-check every proof from scratch.  Needs elan (https://github.com/leanprover/elan).
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.elan/bin:$PATH"
lake exe cache get
lake build
if grep -nE '\bsorry\b|^axiom |native_decide' NS/*.lean; then echo "FORBIDDEN CONSTRUCT"; exit 1; fi
out="$(lake env lean Check.lean)"; echo "$out"
echo "$out" | grep "depends on axioms" | grep -v '\[propext, Classical.choice, Quot.sound\]' && exit 1
echo "OK: all proofs check, only the three standard axioms."
