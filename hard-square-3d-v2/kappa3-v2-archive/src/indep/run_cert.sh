#!/usr/bin/env bash
# Rigorous certificate check for the diagonal-tube bound, independent implementation.
# usage: run_cert.sh a B vector.f32 [threads]
# The vector must be raw little-endian float32, length q^a, indexed by E-layer states
# (index = sum r_i q^i, r_0 least significant; line rank = position of the mask among
# independent sets of C_B in increasing numeric order; E-line i at u = 2i).
# Memory (a=5, B=8): ~0.92 GB (v) + 1.84 GB (y = M^T v, doubles) + ~80 MB per thread.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
a="$1"; B="$2"; vec="$3"; th="${4:-1}"
if [ ! -x "$here/tubecheck" ] || [ "$here/tubecheck.c" -nt "$here/tubecheck" ]; then
  gcc -O2 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -o "$here/tubecheck" "$here/tubecheck.c" -lm
fi
echo "vector: $vec  sha256 $(sha256sum "$vec" | cut -d' ' -f1)"
echo "code:   tubecheck.c sha256 $(sha256sum "$here/tubecheck.c" | cut -d' ' -f1)  commit $(git -C "$here" rev-parse --short HEAD 2>/dev/null || echo '?')"
echo "machine: $(uname -n) $(nproc) cores; threads $th; started $(date -u +%FT%TZ)"
start=$(date +%s)
out="$(OMP_NUM_THREADS="$th" "$here/tubecheck" cert "$a" "$B" "$vec")"
echo "$out"
echo "runtime: $(( $(date +%s) - start )) s"
hex="$(echo "$out" | awk '/^R_UPPER_HEX/{print $2}')"
python3 "$here/kappa_bound.py" "$hex" "$a" "$B" 12
