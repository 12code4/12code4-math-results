#!/bin/bash
# Validation of helixsym against helixcert (independent checker, 2026-12-07).
#   validate.sh BIN_DIR SCRATCH [small|66|all]
# BIN_DIR holds helixsym, symtool and helixcert (built from ../exact-helix/helixcert.c).
# small: for each (a,B,c) below, a random rotation-invariant compressed vector is expanded to the
#        full layout (symtool expand) and
#          u64 : W = M M^T V from `helixsym apply` (compressed) and `helixcert apply` (full) are
#                compared at every full index (symtool cmpw);
#          f32n/f32w/f32h, and f32w with --round 24: the exact R (reduced fraction), the certified
#                10-decimal K and the min ratio (18 decimals) from both programs must agree.
# 66:    (6,6,3) with a random f32n vector, and the lead's uncompressed float iterate
#        (/home/user/scratch/v66c3.bin) compressed and symmetrized (symtool compress/symmetrize).
set -u
BIN=$1; SCR=$2; WHAT=${3:-small}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
mkdir -p "$SCR"; cd "$SCR" || exit 2
fail=0

cert_cmp() {   # a B c kind seed [round]
  local a=$1 B=$2 c=$3 kind=$4 seed=$5 opt=""
  [ -n "${6:-}" ] && opt="--round $6"
  "$BIN/symtool" mkrand $a $B $c $seed $kind cv.f32 || { fail=1; return; }
  "$BIN/symtool" expand $a $B $c cv.f32 fv.f32 4
  "$BIN/helixcert" cert $a $B $c fv.f32 $opt > hc.txt 2> hc.err
  "$BIN/helixsym"  cert $a $B $c cv.f32 $opt > hs.txt 2> hs.err
  local r1 r2 k1 k2 m1 m2
  r1=$(grep 'R (reduced)' hc.txt); r2=$(grep 'R (reduced)' hs.txt)
  k1=$(grep CERTIFIED hc.txt);     k2=$(grep CERTIFIED hs.txt)
  m1=$(grep 'min ratio (lower' hc.txt); m2=$(grep 'min ratio (lower' hs.txt)
  local ys; ys=$(grep -h "Y storage" hc.err hs.err | sed 's/Y storage: //' | tr '\n' ' ')
  if [ -n "$r1" ] && [ "$r1" = "$r2" ] && [ "$k1" = "$k2" ] && [ "$m1" = "$m2" ]; then
    echo "MATCH ($a,$B,$c) $kind $opt seed $seed: $r2; ${k2#CERTIFIED: }; Y [$ys]"
  else
    echo "MISMATCH ($a,$B,$c) $kind $opt seed $seed"; cat hc.txt hc.err hs.txt hs.err; fail=1
  fi
}
apply_cmp() {  # a B c seed
  local a=$1 B=$2 c=$3 seed=$4
  "$BIN/symtool" mkrand $a $B $c $seed u64 cv.u64
  "$BIN/symtool" expand $a $B $c cv.u64 fv.u64 8
  "$BIN/helixcert" apply $a $B $c fv.u64 fw.u128 2>/dev/null
  if ! "$BIN/helixsym" apply $a $B $c cv.u64 cw.u128 2> err.txt; then cat err.txt; fail=1; return; fi
  local o; o=$(grep -h "orbit check (Y" err.txt)
  if "$BIN/symtool" cmpw $a $B $c cw.u128 fw.u128 > cmp.txt; then echo "MATCH ($a,$B,$c) apply: $(cat cmp.txt); $o"
  else echo "MISMATCH ($a,$B,$c) apply: $(cat cmp.txt)"; fail=1; fi
}

if [ "$WHAT" = small ] || [ "$WHAT" = all ]; then
  echo "== small cases (seed 13) =="
  for cs in "4 4 1" "5 4 2" "3 6 1" "6 4 1" "3 4 0" "4 4 2" "4 4 -1" "5 4 0" "5 4 4" "4 6 3" "3 8 1" \
            "4 6 0" "5 6 2" "5 6 -1" "4 8 1" "3 10 2" "7 4 3" "7 4 1" "6 4 3"; do
    apply_cmp $cs 13
    for k in f32n f32w f32h; do cert_cmp $cs $k 13; done
    cert_cmp $cs f32w 13 24
  done
  echo "== sanity: non-invariant input (5,4,2) =="
  "$BIN/symtool" mkrand 5 4 2 3 f32x x.f32
  "$BIN/helixsym" cert 5 4 2 x.f32 2>&1 | grep -E "orbit check \(|ERROR"
  echo "-- with --force (read through canon), the Y orbit check must also fail:"
  "$BIN/helixsym" cert 5 4 2 x.f32 --force 2>&1 | grep -E "orbit check \(Y"
  echo "== sanity: invariant (5,4,2) vector read with c = 1 instead of 2 =="
  "$BIN/symtool" mkrand 5 4 2 3 f32n y.f32
  "$BIN/helixsym" cert 5 4 1 y.f32 2>&1 | grep -E "ERROR|failures"
fi

if [ "$WHAT" = 66 ] || [ "$WHAT" = all ]; then
  echo "== (6,6,3), random f32n vector, seed 5 =="
  cert_cmp 6 6 3 f32n 5
  echo "== (6,6,3), lead's uncompressed iterate v66c3.bin, compressed and symmetrized =="
  "$BIN/symtool" compress 6 6 3 /home/user/scratch/v66c3.bin c66real.f32 4
  "$BIN/helixsym" check 6 6 3 c66real.f32 2>&1 | grep -E "orbit check:"
  "$BIN/symtool" symmetrize 6 6 3 c66real.f32 c66sym.f32 4
  "$BIN/symtool" expand 6 6 3 c66sym.f32 e66sym.f32 4
  "$BIN/helixcert" cert 6 6 3 e66sym.f32 > hc66.txt 2> /dev/null
  "$BIN/helixsym"  cert 6 6 3 c66sym.f32 > hs66.txt 2> hs66.err
  echo "-- helixcert (full layout):"; cat hc66.txt
  echo "-- helixsym (compressed):"; cat hs66.txt
  for key in 'R (reduced)' CERTIFIED 'min ratio (lower'; do
    if [ "$(grep "$key" hc66.txt)" = "$(grep "$key" hs66.txt)" ]; then echo "MATCH: $key"; else echo "MISMATCH: $key"; fail=1; fi
  done
fi
echo "validate.sh: $([ $fail = 0 ] && echo ALL PASSED || echo FAILURES)"
exit $fail
