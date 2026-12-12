#!/bin/bash
cd /home/user/archrun
ulimit -v 7500000
echo "# start $(date -u +%FT%TZ) 4.8^2 k32 (arch_c, u128 keys)"; SCAP=72000000 TCAP=115000000 nice -n 10 python3 rss.py ./arch_c /home/user/math-lab/problems/saw/src/lattices/4-8-8.lat 32 3 7 1189643569/651137086
echo "# start $(date -u +%FT%TZ) 3^3.4^2 k17"; SCAP=62000000 TCAP=172000000 nice -n 10 python3 rss.py ./arch_c_lean /home/user/math-lab/problems/saw/src/lattices/3-3-3-4-4.lat 17 3 5 5313547286/1558531729
echo "# end $(date -u +%FT%TZ)"; touch lane2.DONE
