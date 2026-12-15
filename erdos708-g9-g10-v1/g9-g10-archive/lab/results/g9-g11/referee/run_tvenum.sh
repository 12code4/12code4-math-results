#!/bin/bash
# Referee TV-residue enumeration for GX9/GX10/GX11 and comparison of per-M counts with the session's logs.
cd "$(dirname "$0")"
run() {
  nice -n 19 ./ref_tvenum "$1" "$2" "$3" 2> "tvenum_n$1.log" | sort -u > "tvres_Me_n$1.txt"
  tail -1 "tvenum_n$1.log"
  wc -l < "tvres_Me_n$1.txt"
  if diff <(grep "^M" "tvenum_n$1.log") <(grep "^M" "$4") > /dev/null; then echo "n$1 per-M counts identical"; else echo "n$1 per-M DIFF"; fi
}
run 9 13 ../prep_n9_r11.txt ../tvres_n9_r11.log
run 10 14 ../prep_n10_r12.txt ../tvres_n10_r12.log
run 11 16 ../prep_n11_r14.txt ../tvres_n11_r14.log
