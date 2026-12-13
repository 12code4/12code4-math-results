# Oriented site percolation on Z^2: programs and certificates

Accompanies "A lower bound for the critical probability of oriented site percolation on Z^2" (Juan Hernandez). Code: MIT licence (LICENSE). Text: CC BY 4.0.

Main result: p_c >= 45781/2^16 = 0.6985626..., from the right-edge window chain with k = 22.

- `paper.tex`: source of the paper.
- `src/`: first program: `edge_chain.py` (window chain, value iteration, integer certifier), `thresh2.py` (threshold search), `make_cert.py` (certificate at p = a/2^16), `pipeline.sh`, `test_brute.py`.
- `check2/`: second program, written independently from the mathematical description (directed-rounding bounds and exact big-integer evaluation; `run_all.py` checks all three certificates), with its report.
- `results/`: certificates `cert_k{18,20,22}_a*.npz` (keys `H` = int32 potential indexed by sum_i b_i 2^(i-1), `k`, `a`, `m`, `scale_bits`), logs, SHA-256 of the floating-point potentials.
- `referee/`: an independent check of the proofs and the code, with its own scripts.
- `JOURNAL.md`: lab journal of the computation.

Rerun the check: `cd check2 && python3 run_all.py` (about one minute for k = 22).
