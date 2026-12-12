# SAW v2 second checks (2026-12-06, overnight v2-checks thread)

Big files (x vectors, policy choice bits, the Z3 k=11 Theorem H certificate) are in the project folder
/mnt/project-files/saw-v2-checks/ (not in git); sha256 sums are in upper/sha.txt.

- upper/: independent Collatz–Wielandt re-checks of the lab's policy-3 upper bounds with src/indep_k18/auto_lean.c
  (= the published independent checker auto_c.c, lines 1-152 verbatim, plus a memory-lean OpenMP main).
  Build: gcc 13.3, `gcc -O2 -fopenmp -o auto_lean auto_lean.c -lm`, cloud box 4 cores / 15 GB.
- theoremH/: full stored Theorem H certificates for d = 4, 5, 6 (k = 6), written by `src/z3_certify.py --store`.
  Format in the docstring of `_store_certificate` in z3_certify.py.
- checker/: the helper agent's independent checks (scripts, outputs, report.md).
