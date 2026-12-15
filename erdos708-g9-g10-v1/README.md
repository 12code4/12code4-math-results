# g(9) = 12 and g(10) = 14 in Erdős Problem #708

- **DOI:** [10.5281/zenodo.25205691](https://doi.org/10.5281/zenodo.25205691) (this version; concept DOI for all versions: [10.5281/zenodo.25205690](https://doi.org/10.5281/zenodo.25205690))
- **Zenodo record:** https://zenodo.org/records/25205691
- **Version:** 1.0, published 2026-12-14
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For a set A of n distinct integers at least 2 with M = max A, and a block I of M consecutive positive integers, let h(A, I) be the least size of a set C ⊆ I with ∏A dividing ∏C, and g(n) = sup h(A, I) (Erdős Problem #708). We prove g(9) = 12 and g(10) = 14, and 15 ≤ g(11) ≤ 16 and 17 ≤ g(12) ≤ 18. The method extends the author's earlier proof that g(7) = 9 implies g(8) = 11. The upper bounds for n = 10, 11, 12 use a relay lemma, which reduces the step from g(n−1) ≤ r to g(n) ≤ r + 2 to a finite family of gap-smooth sets, and an exhaustive computation in which the sets of that family that are not settled by a level-domination bound are reduced to representatives, each decided over all blocks by two independently written exact programs. The bound g(9) ≤ 12 combines a computer search for max A ≤ 538; for 539 ≤ max A ≤ 9449, a normal form carried over from the case n = 7, a pruned search, and window-free certificates for the sets the search leaves; and a structural argument of Paliy for max A ≥ 9450. The lower bounds come from explicit hub constructions.

The proof is computer-assisted and was developed with Claude (Anthropic) agents under the author's direction; each search is one implementation, and the sets it leaves were checked by separately written programs; the work was refereed by further AI agents. Two of the certificates for 539 ≤ max A ≤ 9449 use ideas also found by Gemini (Google).

Related work: Erdős and Surányi; Bergström; Tripodo; nil-commits; Hu; Paliy (DenisUkranian/erdos-708-research); Schubr (10.5281/zenodo.24767581); Chen Zhisui; Flanagan; Tröger; Keerthan; AmfixXx.

Files: main.pdf (the note) and g9-g10-archive.zip (code, run records, certificates, referee reports). MANIFEST.sha256 in the archive checks its 1,845 files.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `g9-g10-archive.zip` | 13646769 | `498607a35fa7a30a385e24d0426bacd6` | unpacked into `g9-g10-archive/` (1834 files) |
| `main.pdf` | 407968 | `f8fa1a965a9a3bdf5c56d3caafa13818` | `paper/main.pdf` (identical file) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `g9-g10-archive/lab/notes/` (7 files)
- `g9-g10-archive/lab/notes/gemini-g2-2026-12-14/` (4 files)

The proofs of the lemmas behind the certificates are in the paper. The archive's README still points to `lab/notes/`; those notes, including the exchange with Gemini behind Lemmas 5.4 and 5.5, are in the Zenodo archive.

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
