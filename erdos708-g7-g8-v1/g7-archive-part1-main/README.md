# Code and certificates: g(7) = 9 and g(8) = 11 for Erdős Problem #708

Accompanies the preprint "A second, computer-assisted proof of g(7) = 9 for Erdős Problem #708, and g(8) = 11"
by Juan Hernandez (Independent researcher; 12code4; ORCID 0009-0005-0430-0267; one@12code4.com).

**Status.** Computer-assisted and AI-checked. The mathematics, code and text were produced with Claude
(Anthropic) agents under the author's direction. Every lemma and computation was checked by further AI
referees (Claude models) and the computations were re-run by independent implementations. The author has
read parts of the argument but has not yet reviewed it in full, and no human expert has checked it.

## Layout
- `lab/src/`, `lab/results/`, `lab/notes/`: the lab's code, outputs and proof notes for the computations
  of the preprint (snapshot of the lab repository at commit a091453). Start with
  `lab/notes/g7-dossier-2026-11-claude.md`, the full proof map with every flag and computation.
  Notes `r38_*`–`r53_*` are the AI referee reports.
- `verification/`: the independent verification round of 28 November 2026.
  - `refA/`: re-derivation of the base layer and the large-M route; independent MS search (C).
  - `refB/`: re-derivation of ZR/ZK/ZV/PV, FL/TY and Theorem G2′; independent type enumerator and type DP
    (with and without base values); exact-h control for all 7-sets with max ≤ 16.
  - `exact/`: independent exact solver; the lower-bound witnesses; Lemma GX (all 6072 8-sets, h ≤ 11).
  - `low447/`: the low-range route on 441 ≤ M ≤ 447.
  - `lean/`: Lean 4 + Mathlib formalisation of the elementary layer (definitions, (D), (K), splitting,
    per-prime Hall, periodicity, W′, peeling, h ≤ 2n for M ≥ 8n³). g(7) = 9 is stated there, not proved.
- `MANIFEST.sha256`: checksums of every file.

Each results file records its command, range, machine and runtime. All runs were on free cloud
containers or free GitHub Actions runners.

## Licences
Source code: MIT (`LICENSE-MIT`). Everything else (notes, result tables, certificate data): CC BY 4.0
(`LICENSE-CC-BY-4.0`).
