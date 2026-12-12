#!/bin/bash
# Poll for the lead's READY file every 2 minutes (sleeps <= 60 s), until a deadline (epoch seconds, $1).
D=/mnt/project-files/ice-z3/twist
until [ -f "$D/READY" ]; do
  [ "$(date +%s)" -ge "$1" ] && { echo "TIMEOUT $(date -u)"; exit 1; }
  sleep 60; sleep 60
done
echo "READY found $(date -u)"; cat "$D/READY"; ls -la "$D"
