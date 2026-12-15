#!/bin/sh
# run_partB.sh [jobs] [chunk-regex]   (run from problems/erdos-708)
# Part B of Entry 283 (two-band M in 3000..9449, manifest chunks B..): for each M
#   1. NF9 search with its default leaf certificate (src/g9g11/g9mid_nf9_search_claude.c, "-nf9", gmax 4),
#   2. the ask game (askgame_claude.cpp, T = 12) on every leftover set ("L" line).
# Output: results/g9-g11/twoband/partB/<M>.txt   = one "R" line, then every set the game did not certify;
#         results/g9-g11/twoband/partB/sets/<M>.txt.xz = the game's verdict line for every leftover set.
# Resumable: an M with a result file is skipped.
set -e
JOBS=${1:-4}; RE=${2:-^B}
OUT=results/g9-g11/twoband/partB; BIN=${TMPDIR:-/tmp}/twoband-bin
mkdir -p $OUT/sets $OUT/tmp $BIN
cc -O2 -march=native -o $BIN/g9nf9 src/g9g11/g9mid_nf9_search_claude.c 2>/dev/null
g++ -O2 -std=c++17 -o $BIN/askgame src/g9g11/twoband/askgame_claude.cpp 2>/dev/null
cat > $BIN/one.sh <<'EOS'
#!/bin/sh
BIN=$1; OUT=$2; M=$3
[ -f $OUT/$M.txt ] && exit 0
s=$(date +%s)
$BIN/g9nf9 $M $M -nf9 > $OUT/tmp/$M.o 2> $OUT/tmp/$M.e; rc=$?
grep '^L ' $OUT/tmp/$M.o > $OUT/tmp/$M.L || true
n=$(wc -l < $OUT/tmp/$M.L); sha=$(sha256sum < $OUT/tmp/$M.L | cut -c1-16); s1=$(date +%s)
$BIN/askgame 12 20000000 < $OUT/tmp/$M.L > $OUT/tmp/$M.g; grc=$?
s2=$(date +%s)
ok=$(grep -c '^OK ' $OUT/tmp/$M.g); no=$(grep -c '^NO ' $OUT/tmp/$M.g); to=$(grep -c '^TIMEOUT ' $OUT/tmp/$M.g)
{ echo "R M=$M search_rc=$rc search_secs=$((s1-s)) leaves=$n leaves_sha=$sha game_rc=$grc game_ok=$ok game_no=$no game_timeout=$to game_secs=$((s2-s1))"
  grep -v '^OK \|^#' $OUT/tmp/$M.g || true; } > $OUT/tmp/$M.r
xz -9 -c $OUT/tmp/$M.g > $OUT/sets/$M.txt.xz
mv $OUT/tmp/$M.r $OUT/$M.txt
rm -f $OUT/tmp/$M.o $OUT/tmp/$M.e $OUT/tmp/$M.L $OUT/tmp/$M.g
EOS
chmod +x $BIN/one.sh
grep -E "$RE" results/g9-g11/nf9-run/stage1/manifest.txt | cut -d' ' -f4- | tr ' ' '\n' | grep . | xargs -P $JOBS -n 1 $BIN/one.sh $BIN $OUT
