# Code and certificates: g(9) = 12 and g(10) = 14 for Erdős Problem #708

Accompanies the note "g(9) = 12 and g(10) = 14 in Erdős Problem #708" by Juan Hernandez
(Independent researcher with 12code4; ORCID 0009-0005-0430-0267; one@12code4.com).

**Status.** Computer-assisted. Developed with Claude (Anthropic) agents under the author's direction.
Each enumeration and search of Sections 4 and 5 is one implementation, checked through the proofs of its
rules (in the notes) and through exact checks of the sets it leaves, by the programs and with the coverage
that the paper's tables state. For 13 ≤ max A ≤ 538 (Section 5) every leaf was decided by two independently
written exact programs, except A₃₂, whose second method is the ask game of Lemma 5.6 in two programs
(`mid-search/askgame_T12_389.txt`, `askref_T12_389.txt`). In Section 5.1 every Part A leaf has a Lemma P or
Lemma C certificate re-checked by a second program, and the ask game also holds on all of them; every Part B
leaf is certified by the ask game, a second, separately written program was run on a sample of 6,476 sets, and
the Lemma P/C route for Part B is not complete. The pipeline was refereed by
further AI agents (reports in `lab/results/g9-g11/referee/`, `referee2/`, `referee-nf9/`,
`lab/notes/*referee*`, `lab/results/g9-g11/twoband/referee-284B-R/`, `lab/results/g9-g11/referee-paper/` and `lab/results/g12/referee-g12/`).

## Layout (`lab/` is a snapshot of `problems/erdos-708/` of the lab repository)

- `lab/src/g7f_window2.c`: exact checker 1 (`g7f_window2 T < sets`).
- `lab/src/refg8_hexact_m2_claude.c`: exact checker 2 (`hexact dec T < sets`).
- `lab/src/g9g11/hbox_check_claude.c`: exact checker 3 (`hbox T --auto < sets`), written separately
  from the other two.
- `lab/src/g9g11/gx_*`: the relay runs GX(n, r, T) of Section 4 (prep, residue enumeration,
  dedupe, antichain of maximal demand vectors).
- `lab/src/g9g11/g9small_*`, `g9mid_*`, `run_*search*.sh`: the finite search for g(9) ≤ 12 with
  13 ≤ max A ≤ 538 (Section 5), its leaf filter and its validation against brute force.
- `lab/src/g9g11/hub_lower_check_claude.py`: recomputes every row of the hub-construction table
  (Section 6) from the window itself; output in `lab/results/g9-g11/hub_lower_check.out`.
- `lab/src/g9g11/wit11_scan_claude.py`, `wit12_scan_claude.py`, `classmax11_*`: the witness scans
  mentioned after Theorem 1.4 (no new lower bound; outputs `wit11_k25_*`, `wit12_swap_*`).
- `lab/results/g9-g11/`: run records for n = 9, 10, 11 (`prep_*`, `tvres_*`, `D_*`, `rep_*`,
  `anti_*`, checker outputs `w2*`, `hex*`), the small and mid searches (`small-search/`,
  `mid-search/`; ledger `src/g9g11/g9mid_ledger_claude.py`), and the referee folders.
- Section 5.1 (539 ≤ max A ≤ 9449):
  - `lab/notes/g9-middle-theory-claude-2026-12-13.md` §1, §2, §7: the gap computation (`src/g9g11/gap_u_thresholds_claude.py`),
    the reduction of AmfixXx and the normal form (Lemma 5.3); referee report `lab/results/g9-g11/referee-nf9/`.
  - `lab/src/g9g11/g9mid_nf9_search_claude.c` (run with `-nf9`) and the runners in
    `lab/results/g9-g11/nf9-run/stage1/` (`manifest.txt` lists the 3,281 values of M: chunks A00–A05 are
    Part A, B00–B57 Part B).
  - Lemma 5.4: `src/g9g11/pairpack_cert_claude.c` (search), `verify_pairpack_claude.py` (verifier),
    `notes/pairpack-certificate-*`, referee `notes/pairpack-referee-*`, `src/g9g11/referee-pairpack/`.
  - Lemma 5.5: `src/g9g11/coinc_cert_claude.c`, the independent Rust program `src/g9g11/referee-coinc/lcv/`,
    `notes/coincidence-certificate-*`, referee `notes/coincidence-referee-*`, `results/g9-g11/lemmaC-pooled-2026-12-14/`.
  - Lemma 5.6: `src/g9g11/twoband/askgame_claude.cpp` (and `.py`), the independent `src/g9g11/referee-ask/askref.py`
    and `askref.cpp`, `notes/two-band-askgame-*`, referee data `results/g9-g11/twoband/referee-284B-R/`.
  - Part A: `results/g9-g11/nf9-run/partA-closure/partA_closure.txt.xz` (for each of the 2,615 values of M,
    one stage-1 run and a certificate for each leaf; built by `src/g9g11/partA_closure_claude.py`) and
    `askgame_T12_partA_leaves.txt.xz` (the ask game on all 30,077 leaves).
  - Part B: `results/g9-g11/twoband/partB/` (`SUMMARY.txt`, per-M verdicts in `sets/`).
  - `lab/notes/gemini-g2-2026-12-14/`: the exchange with Gemini behind Lemmas 5.4 and 5.5.
- `lab/notes/referee-paliy-tail-claude-2026-12-14.md`: our check of Paliy's tail (Section 5.2).
- `lab/results/g12/`: the run GX(12, 16, 18), both checkers (`w2_n12_T18.txt`, `hex_n12_T18_p*.txt`,
  `hex_rest/`), and the referee report `referee-g12/`.
- `MANIFEST.sha256`: SHA-256 of every file.

Large intermediate residue files are not included; `lab/results/g9-g11/LARGE-FILES-SHA256.txt`
gives their hashes and line counts, and each is regenerated from `gx_tv_claude.c` by the command in
its `.log` file.

## Claim-to-file map

| claim | files |
|---|---|
| Thm 1.2(a)–(c): g(8) ≤ 11 ⇒ g(9) ≤ 13 ⇒ g(10) ≤ 15 ⇒ g(11) ≤ 17; g(9) ≤ 12 ⇒ g(10) ≤ 14 | runs (9,11,13), (10,13,15), (11,15,17), (10,12,14); `referee/`, `referee2/` |
| Thm 1.2(d) g(10) ≤ 14 ⇒ g(11) ≤ 16 | run (11,14,16) |
| Thm 1.2(e) g(11) ≤ 16 ⇒ g(12) ≤ 18 | `results/g12/` |
| Thm 1.4(a), 13 ≤ max A ≤ 538 | `small-search/`, `mid-search/` and the `g9small_*`, `g9mid_*` programs |
| Thm 1.4(b), 539 ≤ max A ≤ 9449 | `nf9-run/stage1/`, `nf9-run/partA-closure/`, `twoband/partB/`, the programs of Lemmas 5.4–5.6 and their referee folders |
| Thm 1.4(c), max A ≥ 9450 | Paliy's structural tail (cited); our check `notes/referee-paliy-tail-*` |
| Thm 1.3 (lower bounds) | `hub_lower_check_claude.py`, `.out`; `referee/lower_witness.*` |

## Building and running

All programs are plain C (gcc -O2), C++17 (g++ -O2, the ask game), Rust (cargo, `lcv`) or Python 3 (standard library; numpy and scipy's `milp`, which
uses HiGHS, for the witness scans and the MILP cross-checks; networkx for `classmax11_check`). Each results file records its command,
range, runtime and machine in its header or in the journal entry cited in `mid-search/NOTES.txt` and
`small-search/NOTES.txt`. All runs were on cloud containers (4 cores).

## Licences

Source code: MIT (`LICENSE-MIT`). Everything else (notes, result tables, certificate data):
CC BY 4.0 (`LICENSE-CC-BY-4.0`).
