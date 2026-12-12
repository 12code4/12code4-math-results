# Erdős Problem #708: h ≤ 2n whenever max A ≥ n²/2 and n ≠ 15

- **DOI:** [10.5281/zenodo.24997827](https://doi.org/10.5281/zenodo.24997827) (this version; concept DOI for all versions: [10.5281/zenodo.24907368](https://doi.org/10.5281/zenodo.24907368))
- **Zenodo record:** https://zenodo.org/records/24997827
- **Version:** 2, published 2026-12-09
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For a set A of n integers ≥ 2 with M = max A and a window I of M consecutive positive integers, let h(A,I) be the least size of a set B ⊆ I with ∏A | ∏B. Erdős asked whether h(A,I) ≤ 2n always. We prove h(A,I) ≤ 2n for every n-set A with M ≥ n²/2 and every window I, for every n ≥ 1 except n = 15 with M ∈ {113, 115, 116, 118, 119}; for M ≥ 0.55 n² there is no exception. For M ≥ n² and n ≥ 15 we prove h(A,I) ≤ 2n − 2. Part I treats M ≥ n²: it refines the three-class decomposition of Q. Hu and places two elements of A at two positions of their own; the two-anchor idea is due to D. Paliy. Part II treats n²/2 ≤ M < n²: Hall's condition for the remaining pieces is proved by explicit inequalities from an explicit n on, and below that n by a finite certificate run by computer. The full proofs of the inequalities of Part II are in a supplement (Appendices B–I), a separate file of this record. The proof is computer-assisted. Ancillary programs and run records are included.

Changes in version 2: the range M ≥ 0.55 n² of version 1 is extended to M ≥ n²/2, with the records of the computer run that covers the new range; a lemma used but not stated in version 1 is now stated and proved (Lemma K5‴ of the supplement); the author information is in an end block.

This work was done by the author together with AI agents: Anthropic's Claude wrote the proofs, code and text under the author's direction, and Google's Gemini did small-n checks and referee reports in October 2026. The paper has been checked only by AI referees.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `erdos708-supplement.pdf` | 842759 | `7214b8aef7f82be8e733ac4b54dbeedc` | `paper/erdos708-supplement.pdf` (identical file) |
| `erdos708-anc.tar.gz` | 41321698 | `1b3ece3940deb054cc2708319a6066dc` | unpacked into `erdos708-anc/` (4395 files) |
| `erdos708.pdf` | 539541 | `b92d0ef330f006bbda560d6d233e4d1a` | `paper/erdos708.pdf` (identical file) |
| `erdos708-source.tar.gz` | 139519 | `e39c09c3e3fbfab27669e6fb1305107f` | not copied (LaTeX source of the paper); on Zenodo |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `erdos708-anc/part2_src/checker_drafts/` (10 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
