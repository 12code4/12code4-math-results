# Computer-assisted bounds on the bond percolation thresholds of the (4,8²), (4,6,12) and (3,4,6,4) lattices

Juan Hernandez, 12 December 2026. Contact: one@12code4.com.

This archive accompanies the preprint `paper/bond-percolation-bounds.pdf` (source `paper/bond-percolation-bounds.tex`).

- (4,8²), region B4×3:
  - certificate search and checks: `src/b4x3_upper_m2_claude.py`, `src/claude_indep_b4x3_m2_claude.py`, `src/b4x3_guard_wrap_2026_12_claude.py`;
  - results: `results/b4x3_488_m2_claude/`, `results/b4x3_488_push_2026_12/`.
- (4,6,12), region F:
  - core-law gluing and the linear-programme search: `src/fcore*.py`, `src/fcore_engine_m3.c`, `src/law4612.py`, `src/lp4612.py`, `src/run_4612*.sh`;
  - results: `results/m3_4612/` (the 132-entry core law of the upper bound in `cert_F_core_7079776.json`) and `results/4612_*.txt`.
- (3,4,6,4), region R3:
  - programs: `src/archimedean_bond_2026_12/`;
  - certificates `R3lo_cert.*` and `R3up_cert.*`, and the run log `certificates_3464.txt`: `results/archimedean_bond_2026_12/`;
  - the independent referee's own code and runs: `results/archimedean_bond_2026_12/referee/`.
- Shared checkers:
  - exact certificate checker: `src/claude_indep_check.c`;
  - max-flow: `src/closure_flow.c`;
  - region gluing: `src/glue_region.c`, `src/glue_c.py`;
  - substitution pipeline: `src/substitution.py`, `src/archimedean_regions.py`, `src/claude_indep_subst.py`.
- Separately written implementations and their logs: `src/indep4_2026_12/` with `results/indep4_2026_12/`; `src/referee_2026_12_07/` with `results/referee_2026_12_07/`; `src/referee_4612up_m3/`; `src/referee_archimedean_*.py`.
- Internal referee reports: `results/referee_reports/` and `results/archimedean_bond_2026_12/referee/`.
- `SHA256SUMS`: checksums of every file in this archive.

Some comments and logs refer to internal notes and paths of the lab where this work was done; those notes are not part of the archive. Build a C program with `gcc -O3 <name>.c -o <name>`; the Python programs need Python 3 with numpy.

Licences: the code in `src/` is under the MIT licence (`LICENSE-MIT`). The paper and the results are under CC BY 4.0 (`LICENSE-paper`).
