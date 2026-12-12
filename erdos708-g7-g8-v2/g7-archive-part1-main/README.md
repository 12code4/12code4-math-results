# Code and certificates: g(7) = 9 and g(8) = 11 for Erdős Problem #708

Accompanies the preprint "An independent, computer-assisted proof of g(7) = 9 for Erdős Problem #708, and g(8) = 11"
by Juan Hernandez (Independent researcher with 12code4; ORCID 0009-0005-0430-0267; one@12code4.com).

**Status.** Computer-assisted, developed with Claude (Anthropic) agents under the author's direction.
Every lemma was refereed by further AI agents (Claude models), and the computations were reproduced by
independently written programs; for 99 ≤ M ≤ 124 these re-decided all 44,522 window bounds of the
finite check, and all agree.

**Version 2 (28 November 2026)** adds Appendix A to the preprint, our own proofs of g(1), ..., g(6),
and the material for it: the October 2026 n ≤ 6 notes, referee reports, scripts and cloud outputs in
`lab/`, and this round's re-runs and new checks in `verification/small-n/`. It also adds
`verification/partA/`, the full re-decision of the Part A K lines for 99 ≤ M ≤ 124 (29 November 2026). The author has read
Appendix A and found no problems.

## Layout
- `lab/src/`, `lab/results/`, `lab/notes/`: the lab's code, outputs and proof notes for the computations
  of the preprint (snapshot of the lab repository at commit a091453). For n ≤ 6 (Appendix A), start
  with `lab/notes/paper-2026-10.md`; the proofs are `n4-theory-opus.md`, `n5-upper-opus.md`,
  `n5-branches-opus.md`, `r5prime-opus.md` and `n6-rows-opus.md`, and their referee reports are the
  `review-*` notes. Start with
  `lab/notes/g7-dossier-2026-11-claude.md`, the full proof map with every flag and computation.
  Notes `r38_*`–`r53_*` are the AI referee reports.
- `verification/`: the independent verification round of 28 November 2026.
  - `refA/`: re-derivation of the base layer and the large-M route; independent MS search (C).
  - `refB/`: re-derivation of ZR/ZK/ZV/PV, FL/TY and Theorem G2′; independent type enumerator and type DP
    (with and without base values); exact-h control for all 7-sets with max ≤ 16.
  - `exact/`: independent exact solver; the lower-bound witnesses; Lemma GX (all 6072 8-sets, h ≤ 11).
  - `low447/`: the low-range route on 441 ≤ M ≤ 447.
  - `small-n/`: version 2 only. Re-runs of the October n ≤ 6 computations and the new checks of
    Appendix A (triple lemma, GS(M;6) and the 21 sets, lower-bound windows, exhaustive solver runs);
    see its README.
  - `partA/`: version 2 only (29 November 2026). Full re-decision of every K line that Part A uses for
    99 ≤ M ≤ 124 (44,522 lines) by the second checker, with no sampling: all agree. Start with
    `results/RESULT.md` (commands, runtimes, machine, checksums) and `results/compare.txt`. It re-decides
    the window bounds the K lines state.
  - `lean/`: Lean 4 + Mathlib formalisation of the elementary layer (definitions, (D), (K), splitting,
    per-prime Hall, periodicity, W′, peeling, h ≤ 2n for M ≥ 8n³). g(7) = 9 is also stated there.
- `MANIFEST.sha256`: checksums of every file.

Each results file records its command, range, machine and runtime. All runs were on free cloud
containers or free GitHub Actions runners.

## Licences
Source code: MIT (`LICENSE-MIT`). Everything else (notes, result tables, certificate data): CC BY 4.0
(`LICENSE-CC-BY-4.0`).
