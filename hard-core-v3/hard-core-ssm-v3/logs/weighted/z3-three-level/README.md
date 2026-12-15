# Z³ hard-core SSM, three-level sup-potential criterion (Theorem W3), K = 16 — 2026-12-13

Cloud VM (Intel Xeon @ 2.10 GHz, 4 threads), three-level thread. Criterion: `notes/sup-potential-z3.md` §7 (Theorem W3, Lemma D3, fully relaxed configurations; Remark M3: a certificate at λ covers every λ′ ≤ λ). θ = 1 − 2⁻²⁰.

## Result
**λ = 47707/50000 = 0.95414: PASS by two independent exact programs** on the K = 16 rule-B automaton (`pt_kill3r zd 3 16`, KILLR "9 7 1 3 5 4 9 5 7 1 3 0 0", 4,520,222 states, 16,741,091 transitions, sha256 prefix 6162bce660502107).

| λ (P/Q) | w3cert (lead) max bound/z_s | w3check (independent) | verdict |
|---|---|---|---|
| 4769/5000 = 0.9538 | 0.999507643651 | 0.999507636969 | PASS, both |
| 4770/5000 = 0.954 | 0.999791133230 | — | PASS (w3cert) |
| 9541/10000 = 0.9541 | 0.999932887104 | — | PASS (w3cert) |
| **47707/50000 = 0.95414** | **0.999989589809** | **0.999989565842** | **PASS, both** |
| 1909/2000 = 0.9545 (control) | — | 1.000499845053 | FAIL, as expected |

Same vector for every row: `z3m0_16_9538.bin` (+ `.lmu`), the float Perron vector of the three-level map with MLAM=0 (full relaxation) at λ = 0.9538, CW 0.999507637 (`k16_m0_9538.log`, 19 iterations, 1814 s). Hashes of dump, vector and tables: `sha256.txt` (large files are not committed; they live in the VM's /home/user/work3 and are reproducible from the commands below).

## Float threshold (default domains, not relaxed) [heuristic]
`k16_levels3_bisect.log`: 0.953 below (CW 0.99980), 0.953875 below (stopped at first CW < 1), 0.95475 above (1.00060), 0.9565 above (1.00269); the run was stopped at 0.9543125 (CW 1.00007, decreasing slowly, above). So float λ* ∈ (0.953875, 0.9543125).

## Reproduce
```
gcc -O2 -fopenmp -o pt_kill3r src/pt_kill3r.c -lm
KILLR="9 7 1 3 5 4 9 5 7 1 3 0 0" DUMP=d16.bin ./pt_kill3r zd 3 16
gcc -O3 -march=native -fopenmp -o two_eig_m src/z3push/two/two_eig.c -lm
LEVELS=3 MLAM=0 STOPCONV=2e-7 ./two_eig_m d16.bin 0.9538 40 <warm start z or -> z3m0_16_9538.bin
python3 src/indep_w/tables.py 47707 50000 iw_tab_47707_50000.bin
python3 src/z3push/w2cert/tuv_tables.py 47707 50000 16 tuv_47707_50000.bin
gcc -O2 -fopenmp -fno-fast-math -ffp-contract=off -o w3cert src/z3push/w3cert/w3cert.c -lm
OMP_NUM_THREADS=4 ./w3cert d16.bin z3m0_16_9538.bin z3m0_16_9538.bin.lmu iw_tab_47707_50000.bin tuv_47707_50000.bin 47707 50000   # 110 s
gcc -O2 -fno-fast-math -ffp-contract=off -pthread -o w3check src/indep_w3/w3check.c -lm
./w3check check d16.bin z3m0_16_9538.bin 47707 50000 z3m0_16_9538.bin.lmu -t 4                                               # 356 s
```
(The warm start used was the Part A vector `z3_16__0.953875.bin`; any start converges.)
