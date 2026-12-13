# Erdős Problem #708: h ≤ 2n whenever max A ≥ n²/2

- **DOI:** [10.5281/zenodo.25140775](https://doi.org/10.5281/zenodo.25140775) (this version; concept DOI for all versions: [10.5281/zenodo.24907368](https://doi.org/10.5281/zenodo.24907368))
- **Zenodo record:** https://zenodo.org/records/25140775
- **Version:** 3, published 2026-12-13
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For a set A of n integers ≥ 2 with M = max A and a window I of M consecutive positive integers, let h(A,I) be the least size of a set B ⊆ I with ∏A | ∏B. Erdős asked whether h(A,I) ≤ 2n always. We prove h(A,I) ≤ 2n for every n-set A with M ≥ n²/2 and every window I, for every n ≥ 1. For M ≥ n² and n ≥ 15 we prove h(A,I) ≤ 2n − 2. Part I treats M ≥ n²: it refines the three-class decomposition of Q. Hu and places two elements of A at two positions of their own; the two-anchor idea is due to D. Paliy. Part II treats n²/2 ≤ M < n²: Hall's condition for the remaining pieces is proved by explicit inequalities from an explicit n on, and below that n by a finite certificate run by computer. The full proofs of the inequalities of Part II are in a supplement (Appendices B–I), a separate file of this record. Part III gives a proof of h(A,I) ≤ 2n for every n-set A and every window, a variant of an argument of D. Paliy for 2n − 1; it is computer-assisted, through an exact check of one integer inequality for 9 ≤ N ≤ 10⁷ and exact linear-programming certificates for 100 ≤ max A ≤ 2400. Proofs of g(n) ≤ 2n for every n, with Lean developments, are also stated by A. Romman, J. Tripodo and Rian-T, and Paliy states g(n) ≤ 2n − 1. Ancillary programs and run records are included.

Changes in version 3: the case n = 15 with M ∈ {113, 115, 116, 118, 119}, left open in version 2, is settled (Proposition A.9 of Appendix A), so the bound for M ≥ n²/2 holds for every n; Part III is added; the related-results section and the references are updated, including works that appeared after version 2.

This work was done by the author together with AI agents: Anthropic's Claude wrote the proofs, code and text under the author's direction, and Google's Gemini did small-n checks and referee reports in October 2026. The paper has been checked only by AI referees.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `erdos708.pdf` | 625187 | `90604215c133a2f01d61873aa2d46016` | `paper/erdos708.pdf` (identical file) |
| `erdos708-supplement.pdf` | 842365 | `824dd08f9322c6d28773224d2a3211a3` | `paper/erdos708-supplement.pdf` (identical file) |
| `erdos708-anc.tar.gz` | 41374571 | `78b2c68b1490a799fe7bee7edba801a0` | the files new in version 3 are in `erdos708-anc/`; see below |
| `erdos708-source.tar.gz` | 153445 | `b4d2c61ada19b60f43c15e7c2bc34205` | not copied (LaTeX source of the paper); on Zenodo |

Everything in this folder was taken from the published files listed above and checked against the md5 Zenodo gives.

## Ancillary files

The version 3 archive `erdos708-anc.tar.gz` is the version 2 archive plus two new folders. Apart from `README.txt`, every file it shares with version 2 is byte-identical to the copy in [`../erdos708-v2/erdos708-anc/`](../erdos708-v2/erdos708-anc/), so those files are not repeated here. This folder holds what is new:

- `erdos708-anc/README.txt`: the version 3 README of the archive.
- `erdos708-anc/mb12/`: programs and outputs for Part III (the integer inequality for 9 ≤ N ≤ 10⁷, the row certificates and the exact linear-programming checks for 100 ≤ max A ≤ 2400, with an independent second implementation in `mb12/independent/`).
- `erdos708-anc/n15/`: a check of the proposition on n = 15 in Appendix A.

Three empty log files of the archive (`mb12/independent/lp_b/*.log`, 0 bytes) are not copied.

The whole archive is on Zenodo: https://zenodo.org/records/25140775/files/erdos708-anc.tar.gz

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
