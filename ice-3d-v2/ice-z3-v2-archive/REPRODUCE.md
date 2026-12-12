# Reproducing the bounds of "Certified bounds for the ice model on Z^3" (version 2)

Juan Hernandez (Independent researcher with 12code4). Code: MIT licence (`LICENSE-MIT`).
Paper, certificates, vectors and logs: CC BY 4.0 (`LICENSE-paper`).

Linux, gcc >= 11 with OpenMP, Python >= 3.10 (`pip install -r requirements.txt`; most
checks need only the standard library). Paths are relative to the root of this archive.
`JOURNAL.md` is the lab log of this problem (claims tagged [proved], [verified], [sketch],
[heuristic], [literature]); `notes/` holds the internal referee reports. Some logs name the
machines and paths used at the time; they are kept as written. `paper-v1/` is version 1.

## Files of the record
| file | what |
|---|---|
| `ice-z3-v2.pdf` | the paper |
| `ice-z3-v2-archive.zip` | this archive: paper source, all programs, outputs, small vectors, logs, notes |
| `ice-z3-v2-twisted-vectors.zip` | test vectors, logs and exact certificates for <(4,0),(2,6)> (Theorem 1) |
| `ice-z3-v2-4x6-vectors.zip` | test vectors and exact certificates for the 4x6 cross-section |
| `ice-z3-v2-lower-vectors.zip` | test vectors of the lower-bound program R (A_{4,4}, A_{4,5}, B_{2,10}, B_{2,12}) |

Each zip has a `SHA256SUMS`; this archive's is at its root.

## 1. Theorem 1, W <= 2.5399592517 (twisted cross-section <(4,0),(2,6)>)
Exact evaluation (unsigned 128-bit) of the stored floating-point test vectors, read as exact
rationals, in all blocks p = 0..12. About 3.5 minutes on 4 cores.
```
unzip ice-z3-v2-twisted-vectors.zip           # -> tw46/
cd tw46/vectors && sha256sum -c SHA256SUMS && cd ../..
mkdir -p twvec && for p in $(seq 0 12); do ln -sf $PWD/tw46/vectors/b2_v_p$p.bin twvec/v_p$p.bin; done
cd check5tw && gcc -O2 -march=native -fopenmp -o tw_omp tw.c -lm
./runcert.sh 4 6 2 ../twvec ../tw46-exact      # a c b vecdir outdir; ends with finalize.py 24
```
Expected: max = 42068301088378952274179383/8093064276515156 (p = 12), D = 2.5399592517
(`tw46/exact/FINAL.txt`; a second run on 8 Dec 2026 is in `tw46/exact-rerun-2026-12-08/`,
all `.cand` files byte-identical). The vectors were produced by `src/ice_tw.c` (TWIST=2),
see `tw46/README.md`; floating-point reruns need not reproduce them bit for bit.

## 2. 4x6 (W <= 2.5399989357), 4x5 (2.5442156672), 4x4 (2.5523950803)
Same exact evaluator with b = 0 (`check4/tw.c` and `check5tw/tw.c` agree at b = 0).
```
unzip ice-z3-v2-4x6-vectors.zip                # -> r46/p0-8/vectors, r46/p9-12
cd check5tw
for p in $(seq 0 8);  do ./tw_omp cert 4 6 0 $p ../r46/p0-8/vectors/v_p$p.bin ../out46/p$p; done
for p in $(seq 9 12); do ./tw_omp cert 4 6 0 $p ../r46/p9-12/v_p$p.bin ../out46/p$p; done
python3 finalize.py 24 ../out46/p*.cand        # D = 2.5399989357, max from p = 12
cd ../check4 && gcc -O2 -march=native -fopenmp -o tw_omp tw.c -lm
for p in $(seq 0 10); do ./tw_omp cert 4 5 $p vectors45/v_p$p.bin out45/p$p; done
python3 finalize.py 20 out45/p*.cand           # D = 2.5442156672
```
4x4 and the 2xk rows: `check4/vectors44` with `tw_omp cert 4 4 p ...`, and the second
program `check/ice_check.c` (`ice_check m k`, exact; `check/RESULTS.md`); third program
`check3/` (`check3/RESULTS.md`, integer vector and exact Tw in `check3/data/Tv_exact.txt`).

## 3. Twisted <(5,0),(2,4)> (W <= 2.5426635464)
```
cd check5tw && ./runcert.sh 5 4 2 ../results/twist524/vectors ../out524
```
Expected: `results/twist524/FINAL_all_sectors.txt`.

## 4. Theorem 9 / lower bound W >= 2.5206863 (program R, the table of Section 6)
`certify.c` rounds each float vector v to the integer vector w = round(v/max v * 2^50) (entries
>= 1) and evaluates Tw exactly in unsigned 128-bit integers; `cw.py` takes the exact min and
max of (Tw)(a)/w(a) over all states. B_{2,12} needs about 2.5 GB of memory and under a minute
on 4 cores.
```
unzip ice-z3-v2-lower-vectors.zip              # -> lowervec/
cd lowervec && sha256sum -c SHA256SUMS && cd ..
cd lower/progR && gcc -O2 -fopenmp -o certify certify.c -lm
./certify 4 4 0  ../../lowervec/v44.bin 50  && python3 cw.py ../../lowervec/v44.bin    # A_{4,4}
./certify 5 4 0  ../../lowervec/v45.bin 50  && python3 cw.py ../../lowervec/v45.bin    # A_{4,5}
./certify 10 2 1 ../../lowervec/vB.bin 50   && python3 cw.py ../../lowervec/vB.bin     # B_{2,10}
./certify 12 2 1 ../../lowervec/vB12.bin 50 && python3 cw.py ../../lowervec/vB12.bin   # B_{2,12}
python3 check_W.py ../../lowervec               # M=12: 2.5206863 holds; M=10: 2.5206840295 holds
```
Arguments: rows R (the second direction; periodic if the third argument is 1), row length C
(free, dangling ends), periodic flag, vector, scale. The integer vectors' SHA-256 are in
`lowervec/SHA256SUMS_w`; the brackets equal `lower/progR/CERT.txt` exactly
(`lower/progR/recheck-2026-12-08/`). Programs G (directed rounding, `lower/progG`) and H
(exact, `lower/progH`, slightly narrower brackets) are the other two lower-bound programs;
their outputs are in their `cert/` and `out/` folders.
