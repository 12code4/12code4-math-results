# A second, computer-assisted proof of g(7) = 9 for Erdős Problem #708, and g(8) = 11

- **DOI:** [10.5281/zenodo.24624845](https://doi.org/10.5281/zenodo.24624845) (this version; concept DOI for all versions: [10.5281/zenodo.24624843](https://doi.org/10.5281/zenodo.24624843))
- **Zenodo record:** https://zenodo.org/records/24624845
- **Version:** 1.0, published 2026-11-28
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For a set A of n distinct integers at least 2 with M = max A, and a block I of M consecutive positive integers, let h(A, I) be the least size of B ⊆ I with ∏A dividing ∏B, and g(n) = sup h(A, I) (Erdős Problem #708). We give an independent, computer-assisted proof that g(7) = 9, by a normal form for hypothetical 7-sets with h ≥ 10, a valuation-capped dynamic programme bounding h on every window at once, a finite type version of that programme uniform in M, and per-M searches below explicit thresholds. We then show that g(7) = 9 implies g(8) = 11, via a relay theorem and a finite check of 6072 sets; with any proof of g(7) = 9 this gives g(8) = 11.

Computer-assisted and AI-checked: the mathematics, code and text were produced with Claude (Anthropic) agents under the author's direction; every lemma was checked by further AI referees (Claude models), and every computation except parts of the finite check for M ≤ 124 was re-run by an independent implementation. The author has read parts of the argument but has not yet reviewed it in full, and no human expert has checked it. The core elementary lemmas are formalised in Lean 4; the statement g(7) = 9 itself is not proved in Lean.

Prior work: Erdős and Surányi (g(3) = 4); Chen; Bergström (g(4..6), g(7) ≥ 9, g(8) ≥ 11); Tripodo; nil-commits (Lean, g(1..6)); Hu (g(7) = 9, announced first).

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `g7-archive-part2-partA-results.zip` | 8390394 | `4d1e2107f3490c9a82bd6271628f2505` | unpacked into `g7-archive-part2-partA-results/` (67 files) |
| `main.pdf` | 371613 | `ec4bf1b90cc47e088efb93d4e1ba197e` | `paper/main.pdf` (identical file) |
| `g7-archive-part4-refereeB-results.zip` | 5627189 | `846e51c452bd8ac275b3750724bb7902` | unpacked into `g7-archive-part4-refereeB-results/` (14 files) |
| `g7-archive-part1-main.zip` | 6843632 | `2280fa42749b6349e478a6aa9f76970b` | unpacked into `g7-archive-part1-main/` (469 files) |
| `g7-archive-part3-low-range-results.zip` | 8832456 | `3f1df94e1e7e4c360f2eb2065f1939ef` | unpacked into `g7-archive-part3-low-range-results/` (154 files) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `g7-archive-part1-main/lab/notes/` (34 files)
- `g7-archive-part1-main/verification/lean/STATUS.md` (1 file)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
