# An improved upper bound on the growth constant of polyhexes

- **DOI:** [10.5281/zenodo.24859839](https://doi.org/10.5281/zenodo.24859839) (this version; concept DOI for all versions: [10.5281/zenodo.24859838](https://doi.org/10.5281/zenodo.24859838))
- **Zenodo record:** https://zenodo.org/records/24859839
- **Version:** 1, published 2026-12-05
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

We prove that the growth constant of fixed polyhexes (site animals on the triangular lattice, OEIS A001207) satisfies λ ≤ 5.4855, improving the bound λ ≤ 5.9047 of Vöge and Guttmann (2003). Each polyhex is encoded by a depth-first search tree, and the set of such trees is over-approximated by a finite tree grammar in which each node remembers which cells within hexagonal distance R have been tested. With R = 2 the grammar has 67 variables and gives λ ≤ 5.6859 (a worked example); with R = 3 it has 317,952 variables and gives λ ≤ 5.4855. Each bound is certified by an explicit rational supersolution of the polynomial system, checked in exact arithmetic. The method follows Bui's for polyominoes (arXiv:2511.00461): recurrences with nonnegative coefficients certified by a rational supersolution. The difference lies in the system, a depth-first-search grammar. The archive contains the paper (PDF and LaTeX source), the code and the certificates: the R = 3 system was implemented twice and the R = 2 system three times, each implementation with its own exact certificate. This work was done jointly by the author and AI agents (Anthropic's Claude).

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `polyhex-growth-bound.zip` | 5691023 | `31817c9139290b5fbe79920cb0b15915` | unpacked into `polyhex-growth-bound/` (79 files) |
| `polyhex-preprint.pdf` | 301558 | `b5dc2085955f98bd81c6c609396cd75b` | `paper/polyhex-preprint.pdf` (identical file) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `polyhex-growth-bound/paper/` (2 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
