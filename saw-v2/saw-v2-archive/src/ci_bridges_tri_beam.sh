#!/usr/bin/env bash
# Driver for the triangular L = 14 bound with a beam-truncated top span (notes/tri-beam-2026-11-claude.md §5).
# Runs detached on the cloud container (not Actions: the free runners are 2 cores / 7 GB).
# Build first (from the repo root):
#   gcc -O2 -fopenmp -frounding-math -o btri problems/saw/src/bridges_tri.c -lm
# Usage: bash problems/saw/src/ci_bridges_tri_beam.sh l14 [K] [PRED] [EPS] [THREADS]
#   defaults: K = 20000000, PRED = 4.1243, EPS = 1e-8, THREADS = 2
set -euo pipefail
D=problems/saw
mode=${1:-l14}
case "$mode" in
  l14)
    K=${2:-20000000}; P=${3:-4.1243}; E=${4:-1e-8}; T=${5:-2}
    out=$D/results/bridges_tri_L14_beam_run_cloud.txt
    { echo "# commit $(git rev-parse HEAD) ref $(git rev-parse --abbrev-ref HEAD) host $(hostname) nproc $(nproc)"
      ./btri --threads "$T" --brun 14 --pred "$P" --keep "$K" --eps "$E"; } > "$out" 2>&1
    python3 $D/src/bridges_tri_post.py post "$out" --cert-out $D/results/bridges_tri_cert_L14_beam.txt \
        --source "cloud container, bridges_tri.c --brun 14 K=$K, commit $(git rev-parse --short HEAD)" | tee -a "$out"
    cat $D/results/bridges_tri_cert_L14_beam.txt
    ;;
  *) echo "unknown mode $mode"; exit 2 ;;
esac
