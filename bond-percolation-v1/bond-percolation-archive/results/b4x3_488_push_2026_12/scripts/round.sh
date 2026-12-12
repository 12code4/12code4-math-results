#!/bin/bash
# round.sh NAME [NAME2] : runs one or two jobs concurrently while holding /home/user/heavy.lock
S=/tmp/claude-0/s/115505706855/scratchpad/perc
echo "waiting for lock $(date -u +%FT%TZ)"
flock /home/user/heavy.lock bash -c "echo lock acquired \$(date -u +%FT%TZ); for j in $*; do $S/job.sh \$j & done; wait; echo lock released \$(date -u +%FT%TZ)"
