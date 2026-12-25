#!/usr/bin/env bash
# Copies the framework plus dashboard sources into a clone of the repository.
# usage: sync_from_app.sh <app root> <repo clone>
set -e
APP=$1; REPO=$2
mkdir -p "$REPO/weather-sr/dashboard/src"
(cd "$APP/weather-sr" && tar cf - --exclude=runs --exclude=data --exclude=__pycache__ --exclude=dashboard .) | (cd "$REPO/weather-sr" && tar xf -)
cp -r "$APP/src/." "$REPO/weather-sr/dashboard/src/"
rm -f "$REPO/weather-sr/dashboard/src/db/index.ts"
cp "$APP/src/db/index.ts" "$REPO/weather-sr/dashboard/src/db/"
if [ -d "$APP/public/cases" ]; then mkdir -p "$REPO/weather-sr/dashboard/public" && cp -r "$APP/public/cases" "$REPO/weather-sr/dashboard/public/"; fi
cp "$APP/package.json" "$APP/package-lock.json" "$APP/tsconfig.json" "$APP/next.config.ts" "$APP/postcss.config.mjs" "$APP/drizzle.config.json" "$REPO/weather-sr/dashboard/"
