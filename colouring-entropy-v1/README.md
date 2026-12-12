# Certified bounds on the entropy of proper colourings of the honeycomb, square and kagome lattices

- **DOI:** [10.5281/zenodo.24987788](https://doi.org/10.5281/zenodo.24987788) (this version; concept DOI for all versions: [10.5281/zenodo.24987787](https://doi.org/10.5281/zenodo.24987787))
- **Zenodo record:** https://zenodo.org/records/24987788
- **Version:** 1, published 2026-12-08
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For a lattice L let W(L,q) = limB P(B,q)1/|B| be the per-site growth rate of the number of proper q-colourings of boxes B (the ground-state degeneracy per site of the q-state Potts antiferromagnet). Using transfer matrices on cylinders and strips, a positivity argument across the cylinder, and Collatz–Wielandt certificates in floating point with rigorous rounding control, we prove 1.660087615221 ≤ W(hc,3) ≤ 1.660088130787 for the honeycomb lattice, where the lower bound uses a matrix-product test vector in a Rayleigh quotient, and 2.336056640934 ≤ W(sq,4) ≤ 2.336057950608 for the square lattice, where the upper bound uses cylinders wrapped along a diagonal and the lower bound uses free strips of odd width. The same methods give two-sided bounds of width at most 5.2×10−8 for the honeycomb and kagome lattices with q = 4, 5, 6 and for the square lattice with q = 5, 6. Every interval was computed by two independently written programs.

The proof is computer-assisted. This work was carried out by the author together with AI systems (Anthropic's Claude); see the acknowledgements in the paper. It has not yet been refereed. The archive colouring-entropy-archive.zip contains the paper source, the programs and the certificates, including the matrices for bond dimension 32.

Prior work: Baxter; Biggs; Lieb; Salas; Shrock and Tsai; Chang and Shrock; Lundow and Markström; Calkin and Wilf; Engel; Friedland and Peled; Davies; Sah, Sawhney, Stoner and Zhao; Thomassen (Open Problem Garden); calgulbenkian (open GitHub pull requests).

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `colouring-entropy.pdf` | 338195 | `bb4aafa6e9824269d8215410179b5c8f` | `paper/colouring-entropy.pdf` (identical file) |
| `colouring-entropy-archive.zip` | 627519 | `4377d953e94089f532c46087cc59d5a7` | unpacked into `colouring-entropy-archive/` (123 files) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `colouring-entropy-archive/paper/` (2 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
