# Erdős Problem #708: h ≤ 2n whenever max A ≥ 0.55 n²

- **DOI:** [10.5281/zenodo.24907369](https://doi.org/10.5281/zenodo.24907369) (this version; concept DOI for all versions: [10.5281/zenodo.24907368](https://doi.org/10.5281/zenodo.24907368))
- **Zenodo record:** https://zenodo.org/records/24907369
- **Version:** 1, published 2026-12-06
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For a set A of n integers greater than 1 with maximum M, let h(A,I) be the least number of elements of a window I of M consecutive positive integers whose product is divisible by the product of A. We prove h(A,I) ≤ 2n for every n, every n-set A with M ≥ 0.55 n², and every window I, and for every n-set with M ≥ n²/2 that is gap-smooth (a class of sets to which the general bound reduces) or has n ≥ 597. Part I proves the range M ≥ n² for every n, by a written argument for n ≥ 15 with finite checks of its constants and a finite check for n ≤ 14, and for n ≥ 15 improves the bound there to h(A,I) ≤ 2n − 2, with two elements of A placed at two positions of their own (each whole, or split across the two in one degenerate case); the two-anchor idea is due to D. Paliy; Part II reaches 0.55 n² with explicit band inequalities and an exact certificate for the remaining finitely many (n, M). The full proofs of the row inequalities of Part II are in a supplement (Appendices B–I), a separate file of this record. Ancillary programs and run records are included.

Part I refines the three-class decomposition of Q. Hu. Separately, D. Paliy states bounds as strong or stronger in parts of this range (2n − 2 for 2 ≤ n ≤ 100 at every M; 2n − 1 when ⌊√M⌋ ≥ 4n/5 + 3 for n beyond an unspecified threshold). Both results are computer-assisted. The work has been checked only by AI referees; no human referee has checked it.

This work was done by the author together with AI agents: Anthropic's Claude wrote the proofs, code and text under the author's direction, and Google's Gemini did small-n checks and referee reports in October 2026.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `erdos708.pdf` | 535517 | `041f79157b3c78b3422aabe9129fe38e` | `paper/erdos708.pdf` (identical file) |
| `erdos708-source.tar.gz` | 137309 | `74cbf1ae4b13703c8dc2f9761bb1e140` | not copied (LaTeX source of the paper); on Zenodo |
| `erdos708-anc.tar.gz` | 1408238 | `809e34e53cb0bba61ed2e7418467908a` | unpacked into `erdos708-anc/` (869 files) |
| `erdos708-supplement.pdf` | 844794 | `4029ad18a7279a6be654dea73181190a` | `paper/erdos708-supplement.pdf` (identical file) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `erdos708-anc/part2_src/checker_drafts/` (10 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
