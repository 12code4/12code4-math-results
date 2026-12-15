#!/bin/bash
# poll the inbox every 3 minutes until $1 (epoch seconds)
cd "$(dirname "$0")"
until [ "$(date +%s)" -ge "$1" ]; do
  python3 process_inbox.py >> poll.log 2>&1
  sleep 180
done
