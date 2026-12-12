# An improved upper bound on the growth constant of polyhexes: code and certificates

Companion archive to the paper *An improved upper bound on the growth constant of polyhexes* by Juan Hernandez (Independent researcher with 12code4; ORCID 0009-0005-0430-0267; one@12code4.com).

**Result.** The growth constant of fixed polyhexes (site animals on the triangular lattice, OEIS A001207) satisfies **λ ≤ 5.4855**. This improves the bound λ ≤ 5.9047 of Vöge and Guttmann (2003). The paper also proves λ ≤ 5.6859, with radius 2, as a worked example.

## Contents
- `paper/`: `main.tex` and `main.pdf`.
- **Radius 3 (Theorem 1, λ ≤ 5.4855).** Two independent implementations, each with its own exact certificate at x0 = 2000/10971.
  - `src/wgram.c` (with `wgram.py`, `crit_cert.py`, `cert_wgram.py`) builds the generalised window grammar in factored (chain) form, locates the critical point and checks certificates exactly in 128/256-bit integer arithmetic.
    - Spec: `results/R3_best.spec` (the window B_3 as 37 axial cells, non-root order 5 1 0 2 4 3, root order 0..5).
    - Certificate: `results/cert_R3_best_5.4855.txt`, sha256 `1accb00cbf905df90285471cc983a3bfc4fdb62a40c62062f6ac865266f2d577`.
    - See `results/README_R3_best.md`.
    - `src/gram_ref.py` and `src/validate_wgram.py` compare the factored system with a direct expanded build on small windows.
  - `check4/`: the second implementation.
    - `gbuild.c` builds the closure and a DAG whose root-to-leaf paths are the monomials of the expanded system.
    - `gsolve.c` provides the numerics and the series.
    - `certify.py` is the exact big-integer check.
    - `bruteforce.py` and `bruteforce_c.py` run Lemma 3 in lock-step, n ≤ 9.
    - Config: `check4/certs/R3_ordm11.cfg`. Certificate: `check4/certs/cert_R3_10971_2000_hex.txt`, sha256 `1011d8118a3a2d46d93a1a020bd4ddb12c84384a66b7ef0316f304f89d538a46`. It holds double-precision hex values, which the checker converts exactly to (⌈2^100 y⌉+1)/2^100.
- **Radius 2 (Proposition, λ ≤ 5.6859).** Three independent implementations, as in the first version of this archive.
  - `src/dfs_state.py`, `src/mpsolve.py`, `src/certify.py`, `src/certify_dfs.py`, `src/validate_dfs.py`, `src/series.py`.
  - `results/cert_dfs_R2_56859_10000.json`, sha256 `6e5f915b746e68a4b2adf5ab98a42997e3410e0f686b6bd5a4bf5a8cc0926231`.
  - `recheck2/`, `recheck3/`.
- **The 29-cell window (Remark 3).** Specs `results/fwd29_*.spec` and certificates `results/cert_fwd29_*.txt` (λ ≤ 5.6334 and 5.6316). The second program's certificates for the same window are in `check4/certs/`.
- Logs: `results/logs/` (order sweep at R = 2, certificate runs) and `check4/logs/` (closure, exact check, brute force n ≤ 9 and the series at R = 3).

## Reproduce
Requirements: Python 3 (tested with 3.13); numpy, scipy and gmpy2 (tested with numpy 2.5.3, scipy 1.18 and gmpy2 2.3.2); gcc with OpenMP. The radius-3 checks need about 2 GB of RAM.

Radius 3, first program (about 6 s):
```
cd src
gcc -O2 -fopenmp -DWGRAM_MAIN -o wgram wgram.c
./wgram ../results/R3_best.spec ../results/cert_R3_best_5.4855.txt
```
Radius 3, second program (build about 7 s, exact check about 15 s):
```
cd check4
gcc -O2 -Wall -o gbuild gbuild.c && mkdir -p work
./gbuild certs/R3_ordm11.cfg work/r3
python3 certify.py work/r3 certs/cert_R3_10971_2000_hex.txt 10971/2000 100
```
`check4/run_R3.sh` runs the whole radius-3 pipeline: series, critical-point fit, exact check and brute force n ≤ 9. It takes about 10 minutes.

Radius 2:
```
cd src
python3 certify_dfs.py 2 56859/10000   # rebuild, certify, exact check (~5 s); rewrites the json byte-identically
python3 validate_dfs.py 2 8            # brute force, n <= 8
python3 series.py 2 12                 # grammar coefficients
```

Every exact check verifies y_v ≥ x0 · Φ_v(y) for every variable v. By the supersolution lemma of the paper (and, for the factored form, the factored-certificate lemma), this gives n·A(n) ≤ y_root · x0^{-n}.

## Licence
- Code: MIT (see `LICENSE`).
- Paper (`paper/`): CC BY 4.0 (see `LICENSE-paper`).

## AI use
This work was done jointly by the author and AI agents (Anthropic's Claude). The radius-2 system was implemented three times and the radius-3 system twice. In each case the later implementations were written in separate sessions without access to the earlier code. The author is responsible for the content.
