#!/usr/bin/env bash
# Wait until the machine has at least $1 GB available (free -g, "available" column), checking every 30 s.
# Phase-2 rule of machine 3: do not start a run while less than 4 GB is available (Claude, 2026-11-27).
need=${1:-4}
while :; do
  av=$(free -g | awk '/^Mem:/ {print $7}')
  [ "$av" -ge "$need" ] && break
  echo "## $(date -u +%FT%TZ) memgate: available ${av} GB < ${need} GB, waiting" >&2
  sleep 30
done
