#!/usr/bin/env bash
# Copy the sandbox project (app at root, python package in weather-sr/) into a repo checkout.
#   bash weather-sr/sync_from_app.sh /path/to/repo      (run from the app root)
set -e
DEST="$1/weather-sr"
mkdir -p "$DEST/dashboard"
(cd weather-sr && tar --exclude=__pycache__ --exclude=runs -cf - .) | tar -xf - -C "$DEST"
tar -cf - src public package.json package-lock.json next.config.ts tsconfig.json postcss.config.mjs drizzle.config.json | tar -xf - -C "$DEST/dashboard"
