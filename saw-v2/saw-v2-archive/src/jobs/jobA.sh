#!/usr/bin/env bash
# Actions job A: degree-5 lattices and 3.4.6.4 (two lanes, 1 thread each)
LANE_VMEM_KB=3200000 bash problems/saw/src/ci_bridges_per_batch.sh "3-3-3-3-6:1300:--sbud 10000 --sel 10000 --scalar-check+3-3-3-4-4:1300:--sbud 10000 --sel 10000 --scalar-check" "3-3-4-3-4:1300:--sbud 10000 --sel 10000 --scalar-check+3-4-6-4:1300:--sbud 10000 --sel 10000 --scalar-check"
