#!/usr/bin/env bash
# Actions job B: 4.6.12 and 4.8^2, height (1,1) of the integer embedding, sweep (1,-1)
LANE_VMEM_KB=3300000 bash problems/saw/src/ci_bridges_per_batch.sh "4-6-12:2700:--force '1 1 1 -1|-' --wstart 14 --scalar-check" "4-8-8:2700:--force '1 1 1 -1|-' --wstart 20"
