#!/usr/bin/env bash
# Actions job K: record-certifying kagome run, span W = 20, height (1,1) of the exact embedding kagome36.lat,
# sweep (1,-1), mirror symmetry (x,y)->(y,x). Target: Jensen 2004's 2.548497 (local W <= 14 gave 2.543230;
# extrapolation W=19: ~2.5487, W=20: ~2.5495 [heuristic]).
D=problems/saw/src
echo "# build: gcc -O2 -fopenmp -frounding-math -o bper $D/bridges_per.c -lm"
echo "# machine: $(nproc) cores, $(free -g | awk '/Mem:/{print $2}') GB; date $(date -u +%FT%TZ); commit $(git rev-parse HEAD)"
echo "## validation: TM series vs brute force (kagome, h=(1,1), W <= 5, n <= 10)"
./bper $D/lattices/kagome36.lat 1 1 1 -1 --series 5 10 > ser.txt
python3 $D/bridges_per_brute.py $D/lattices/kagome36.lat 1 1 --wmax 5 --nmax 10 --ser ser.txt
echo "## production W=20"
/usr/bin/time -v ./bper $D/lattices/kagome36.lat 1 1 1 -1 --sym 0 1 1 0 --run 20 2.5494 --newton 8 --eps 1e-9 > run20.txt 2> time20.txt
grep -v '^CERT\|^LOW\|^DB' run20.txt
grep -E "Elapsed|Maximum resident" time20.txt
echo "## exact post-processing"
python3 $D/bridges_per_post.py post run20.txt --cert-out cert20.txt
cat cert20.txt
