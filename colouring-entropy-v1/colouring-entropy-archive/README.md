# Certified bounds on the entropy of proper colourings of the honeycomb, square and kagome lattices

Juan Hernandez, 8 December 2026. Contact: one@12code4.com.

This archive accompanies the preprint `paper/colouring-entropy.pdf` (source `paper/colouring-entropy.tex`).

- `src/`: the programs (C and Python). Build a C program with `gcc -O3 -march=native -fopenmp <name>.c -o <name> -lm`.
  - Transfer matrices and Collatz–Wielandt bounds: `hc3_cyl.c`, `hc3_upper2.c`, `hcq_cyl.c`, `kag_cyl.c`, `sq_diag.c`, `sq_free.c`, `sq_upper2.c`, with the bound scripts `*_bound.py`, `*_bounds.py` and `*_upper2.py`.
  - Matrix-product lower bound for q = 3 on the honeycomb lattice: `hc3_mps_lower.py`, `hc3_mps_runbig.py`, and the two certifiers `hc3_mps_certify.py` and `hc3_mps_certify2.py`.
  - Checks against brute-force counts on small tori, cylinders and strips: `check_*.py`.
  - The second, independently written program for the free-strip square-lattice bounds is `sq_free_second.c`, with its validation `check_sq_free_second.py`. They are called `lam.c` and `validate.py` in `results/sqfree/second/README.txt`.
- `results/`: logs, enclosures and certificates, by lattice (`hc3`, `hcq`, `kag`, `sqdiag`, `sqfree`). `results/hc3/mps/` holds the matrix-product tensors `P_D*.npy` and the certificates `cert_D*.json`, including `cert_D32.json` (bond dimension 32).
- `SHA256SUMS`: checksums of every file in this archive.

Licences: the code in `src/` is under the MIT licence (`LICENSE-MIT`); the paper and the results are under CC BY 4.0 (`LICENSE-paper`).
