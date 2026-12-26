#!/usr/bin/env bash
# Push the round-4 tree into the repository clone and commit it.
#
# Usage: scripts/push.sh "<commit message>"
#
# The sandbox project root is the source of truth for round 4. This script
# rsyncs it into the repository clone at /tmp/nrc (branch folk / omni-r4) and
# commits+pushes. Token is passed as a one-shot credential helper, never written
# to .git/config, never committed.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
APP="$(dirname "$ROOT")"
MSG="${1:-round 4 increment}"
CLONE="${CLONE:-/tmp/nrc}"
BRANCH="${BRANCH:-obs-r4}"
TOKEN="${GITHUB_TOKEN:?GITHUB_TOKEN must be set}"
REMOTE="https://github.com/mumu123-Del/nrc-turbulence-closure.git"

if [ ! -d "$CLONE/.git" ]; then
  git -c credential.helper= clone "$REMOTE" "$CLONE" 2>/dev/null || true
fi

cd "$CLONE"
git -c credential.helper= fetch origin 2>&1 | tail -2 || true

# work on the round-4 branch, based on the default branch tip
DEFAULT="$(git symbolic-ref refs/remotes/origin/HEAD 2>/dev/null | sed 's@refs/remotes/origin/@@' || echo folk)"
if ! git show-ref --verify --quiet "refs/heads/$DEFAULT"; then DEFAULT=folk; fi
git checkout -q "$DEFAULT" 2>/dev/null || git checkout -q -B "$DEFAULT" "origin/$DEFAULT"
git pull -q --no-rebase origin "$DEFAULT" 2>/dev/null || true
git branch -q -f "$BRANCH"
git checkout -q "$BRANCH"

# --- sync without rsync (not installed here) -------------------------------------
sync_tree() {  # sync_tree <src> <dst>
  rm -rf "$2"; mkdir -p "$(dirname "$2")"; cp -a "$1" "$2"
}
rm -rf "$CLONE/nrc-omega"
mkdir -p "$CLONE/nrc-omega"
find "$ROOT/nrc-omega" -name '__pycache__' -prune -exec rm -rf {} + 2>/dev/null || true
sync_tree "$ROOT/nrc" "$CLONE/nrc-omega/nrc"
sync_tree "$ROOT/scripts" "$CLONE/nrc-omega/scripts"
sync_tree "$ROOT/results" "$CLONE/nrc-omega/results"
for f in README.md PREREGISTRATION_4.md FRAMEWORK.md ROUND4.md HANDOFF.md; do
  [ -f "$ROOT/$f" ] && cp "$ROOT/$f" "$CLONE/nrc-omega/$f"
done

# the Next.js research console (sandbox root) lives in nrc-omega/web
mkdir -p "$CLONE/nrc-omega/web/src" "$CLONE/nrc-omega/web/public"
rm -rf "$CLONE/nrc-omega/web/src"; cp -a "$APP/src" "$CLONE/nrc-omega/web/src"
for f in package.json tsconfig.json next.config.ts postcss.config.mjs eslint.config.mjs drizzle.config.json package-lock.json; do
  [ -f "$ROOT/$f" ] && cp "$ROOT/$f" "$CLONE/nrc-omega/web/$f"
done
if [ -d "$APP/public" ]; then rm -rf "$CLONE/nrc-omega/web/public"; cp -a "$APP/public" "$CLONE/nrc-omega/web/public"; fi

git add -A nrc-omega
if git diff --cached --quiet; then
  echo "nothing to commit"
else
  git -c user.name='mumu123-Del' -c user.email='306842639+mumu123-Del@users.noreply.github.com' \
    commit -q -m "$MSG"
fi
git -c credential.helper='!f() { echo "username=x-access-token"; echo "password='"$TOKEN"'"; }; f' \
  push -q origin "$BRANCH" 2>&1 | tail -3
echo "pushed: $(git log -1 --oneline)"
