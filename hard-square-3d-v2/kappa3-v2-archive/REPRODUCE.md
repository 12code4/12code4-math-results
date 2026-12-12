# Reproducing the bounds of version 2 (κ₃ ≤ 1.4373582)

This archive accompanies *A diagonal transfer-matrix upper bound for the hard-core entropy of Z³*,
version 2 (Juan Hernandez, `paper/kappa3-upper-v2.pdf`). Run every command from the archive
root (`kappa3-v2-archive/`) on Linux with gcc (OpenMP) and Python 3. The certificate scripts need only the
Python standard library.

Version 1's certificates for the untwisted tubes (6,6) and (5,8) are reproduced as described in
`REPRODUCE-v1.md`. Their test vectors `v66.bin` and `v58.bin.part0*` are in the version 1 record
(doi:10.5281/zenodo.24859666). This file covers the two helical tubes that are new in version 2.

## 0. Test vectors (separate files in the record)

| file | what | SHA-256 |
|---|---|---|
| `v76c3-it14.bin.gz` | (a,B,c) = (7,6,3), gzip | `7b94276e2dd8ea6ae9a9bd5f90a4ec6c68a2d672b0e508836326b024dda02857` |
| (unzipped) `v76c3_it14.bin` | 302,221,931 float32 LE, rotation-compressed layout | `c9098c51e55f302218299f14998e5acda2f1c7057c033c97c245b193742d7536` |
| `v58c2-packed.bin` | (5,8,2), packed (valid states only) | `4ace52c287eeaa9afbb560cda83f7c656ea0a8e41f5b55286072609ed1dffe0c` |
| (unpacked) `v58c2.bin` | 55⁵ float32 LE, zeros on invalid tuples | `1a6829181c15e2afe6173831a00790fec645f3c85dd032e4075ae286e04d6d2e` |

```
gunzip -k v76c3-it14.bin.gz && mv v76c3-it14.bin v76c3_it14.bin
cp v58c2-packed.bin v58c2_packed.bin
gcc -O2 -o pack src/helix_pack.c && ./pack 5 8 2 v58c2_packed.bin v58c2.bin 1
sha256sum v76c3_it14.bin v58c2_packed.bin v58c2.bin
```

## 1. (7,6,3): κ₃ ≤ 1.4373581022

Upward-rounded Collatz–Wielandt pass (about 7 minutes on 4 cores, buffers about 8.3 GB):
```
gcc -O2 -fopenmp -frounding-math -o dths src/diagtube_helix_sym.c -lm
./dths 7 6 3 1 -c v76c3_it14.bin
python3 -I src/root_up.py 17197252302354.996 42        # second argument is N, not 2N
```
Expected: `orbit check: 0 mismatches`, `lambda_upper=17197252302354.996`, and κ₃ ≤ 1.4373581270
(`results/helix-symcert76c3-2026-12-07.txt`).

Exact integer certificate (independent program, works on the compressed layout):
```
cd src/exact-helix-sym && gcc -O2 -fopenmp -o helixsym helixsym.c -lm
OMP_NUM_THREADS=4 ./helixsym cert 7 6 3 ../../v76c3_it14.bin
```
Expected (`results/helix-exactsymcert76c3-2026-12-07.txt`): R = 668162840195709766491597/38852939776,
`CERTIFIED: K = 1.4373581022 satisfies K^84 >= R`, min ratio 154574021749049600950945/8988315648
(λ^{1/84} ≥ 1.4373580925 for this tube). Validation of the program against the uncompressed
exact program and a brute-force counter: `./validate.sh BIN SCRATCH small` (log:
`src/exact-helix-sym/validation-2026-12-07.log`).

## 2. (5,8,2): κ₃ ≤ 1.4374312132

```
gcc -O2 -fopenmp -frounding-math -o dth src/diagtube_helix.c -lm
./dth 5 8 2 0 -c v58c2.bin                              # about 12.6 GB
python3 -I src/root_up.py 4045445053132.4033 40
cd src/exact-helix && gcc -O3 -march=native -fopenmp -o helixcert helixcert.c -lm
./helixcert cert 5 8 2 ../../v58c2.bin
```
Expected: `lambda_upper=4045445053132.4033` (κ₃ ≤ 1.4374312387,
`results/helix-cert58c2-2026-12-07.txt`) and R = 48701892466578588410147/12038715392,
κ₃ ≤ 1.4374312132 (`results/helix-exactcert58c2-2026-12-07.txt`).

## 3. Small cases

`src/exact-helix/validate_helix.py` compares |I(Z³/Γ_L)|, counted from (x,y,z), with
tr((M_c M_cᵀ)^L) on small tubes (see `src/exact-helix/README.md`).

## 4. Paper

`paper/kappa3-upper-v2.tex` builds with `pdflatex` (run twice).

## Licences

Programs: MIT (`LICENSE-MIT`). Paper, results, notes and data: CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`).
