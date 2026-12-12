#!/usr/bin/env bash
# Actions job C: kagome (height (1,1)) and the honeycomb sanity check (Jensen geometry, spans 6L)
LANE_VMEM_KB=3300000 bash problems/saw/src/ci_bridges_per_batch.sh "kagome36:2700:--force '1 1 1 -1|-' --wstart 8" "honeycomb:2700:--force '3 3 1 -1|-2,0' --wstart 6 --wstep 6 --wcap 150"
