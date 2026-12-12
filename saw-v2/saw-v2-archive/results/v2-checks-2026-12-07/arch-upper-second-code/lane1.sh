#!/bin/bash
cd /home/user/archrun
ulimit -v 7500000
echo "# start $(date -u +%FT%TZ) 3.4.6.4 k21"; SCAP=117000000 TCAP=255000000 nice -n 10 python3 rss.py ./arch_c_lean /home/user/math-lab/problems/saw/src/lattices/3-4-6-4.lat 21 3 5 7592328236/2918107634
echo "# start $(date -u +%FT%TZ) 3^2.4.3.4 k16"; SCAP=47000000 TCAP=132000000 nice -n 10 python3 rss.py ./arch_c_lean /home/user/math-lab/problems/saw/src/lattices/3-3-4-3-4.lat 16 3 5 2383182818/693386006
echo "# end $(date -u +%FT%TZ)"; touch lane1.DONE
