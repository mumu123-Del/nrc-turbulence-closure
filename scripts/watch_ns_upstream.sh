#!/usr/bin/env bash
# Has the Alpoge-Buckmaster repository changed since the audited commit (certificate released)?
set -euo pipefail
AUDITED=ad53419
d=$(mktemp -d)
git clone -q https://github.com/tristanbuckmaster/navier-stokes "$d"
head=$(git -C "$d" rev-parse --short=7 HEAD)
if [ "$head" = "$AUDITED" ]; then
  echo "unchanged since $AUDITED (audit in docs/ns-status-2026-12.md still applies)"
else
  echo "CHANGED: $AUDITED -> $head"; git -C "$d" diff --stat "$AUDITED"..HEAD | tail -30
fi
rm -rf "$d"
