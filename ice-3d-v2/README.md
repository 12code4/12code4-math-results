# Certified bounds for the ice model on Z^3

- **DOI:** [10.5281/zenodo.25037574](https://doi.org/10.5281/zenodo.25037574) (this version; concept DOI for all versions: [10.5281/zenodo.24873313](https://doi.org/10.5281/zenodo.24873313))
- **Zenodo record:** https://zenodo.org/records/25037574
- **Version:** 2, published 2026-12-10
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

Let W be the growth constant of the number of Eulerian orientations of the simple cubic lattice Z3, that is, of orientations with three incoming and three outgoing edges at every vertex (the three-dimensional ice-type model); numerically W ≈ 2.5224. We prove 2.5206863 ≤ W ≤ 2.5399592517.

Upper bound: by the 2-cover inequality of Csikvári and Imolay and the limit theorem of Bencs, Borbényi and Csikvári, the n-th root of the top eigenvalue of every layer transfer matrix of Z3 whose cross-section has n sites and both sides at least 3 is an upper bound for W, and the same holds for twisted cross-sections Z2/Λ when Λ has no nonzero vector of ℓ1-norm at most 2. Certifying this eigenvalue for the 24-site twisted cross-section ⟨(4,0),(2,6)⟩ gives W ≤ 2.5399592517; the 4×6 cross-section gives W ≤ 2.5399989357, and version 1 gave W ≤ 2.5442156672 from 4×5. Lower bound: applying the ratio inequality of Friedland and Peled twice, with transfer matrices with free (dangling-edge) boundaries and a reflection step for a thin slab, and certifying three spectral radii in exact integer arithmetic, gives W ≥ 2.5206863. For comparison, Las Vergnas's bound for regular graphs gives W ≤ 2.982, and Srimani, Verstraëte and Yang's lower bound for regular graphs evaluates to 2.51675 for cubic tori.

Every bound is a rational number certified by Collatz–Wielandt test vectors evaluated in exact integer arithmetic (and, for the upper bounds, also with directed rounding); test vectors, exact certificates and programs are included. This work was carried out by the author together with AI systems (Anthropic's Claude); see the statement on the use of AI in the paper. It has not yet been refereed.

Other work credited in the paper includes: Pauling; Lieb; Schrijver; Las Vergnas; Isaev, McKay and Zhang; Srimani, Verstraëte and Yang; Csikvári and Imolay; Bencs, Borbényi and Csikvári; Friedland and Peled; Friedland; Calkin and Wilf; Ciucu; Lundow; He; Chen and Ran; Canals; and an online manuscript on ice I by the GitHub user SUPERkelesss.

Files: ice-z3-v2.pdf; ice-z3-v2-archive.zip (paper source, all programs, outputs, small vectors, logs, lab journal, referee notes, REPRODUCE.md, SHA256SUMS); ice-z3-v2-twisted-vectors.zip (Theorem 1); ice-z3-v2-4x6-vectors.zip; ice-z3-v2-lower-vectors.zip (lower bound).

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `ice-z3-v2.pdf` | 305416 | `30918f8f046d0223d928cf3322a78b31` | `paper/ice-z3-v2.pdf` (identical file) |
| `ice-z3-v2-archive.zip` | 6202107 | `02b3a90a05309875149ec5dd27eb4931` | unpacked into `ice-z3-v2-archive/` (427 files) |
| `ice-z3-v2-twisted-vectors.zip` | 51573368 | `badf3b4b3ea80bca4346d53e7c6e50de` | unpacked into `ice-z3-v2-twisted-vectors/` (87 files) |
| `ice-z3-v2-4x6-vectors.zip` | 51733949 | `14745988da87438a9e9dc9795c19615f` | unpacked into `ice-z3-v2-4x6-vectors/` (67 files) |
| `ice-z3-v2-lower-vectors.zip` | 130630457 | `50e78fbcfdb1ea8f9343cb9c1c7f4114` | on Zenodo only (over 100 MB): https://zenodo.org/records/25037574/files/ice-z3-v2-lower-vectors.zip?download=1 |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Large files kept on Zenodo

GitHub does not accept files over 100 MB, so these stay on Zenodo:

- `ice-z3-v2-lower-vectors.zip` (130630457 bytes, md5 `50e78fbcfdb1ea8f9343cb9c1c7f4114`): https://zenodo.org/records/25037574/files/ice-z3-v2-lower-vectors.zip?download=1

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `ice-z3-v2-archive/JOURNAL.md` (1 file)
- `ice-z3-v2-archive/STATUS.md` (1 file)
- `ice-z3-v2-archive/notes/` (11 files)
- `ice-z3-v2-archive/paper-v1/` (3 files)
- `ice-z3-v2-archive/paper-v1/arxiv/` (3 files)
- `ice-z3-v2-archive/paper-v1/v2/` (1 file)
- `ice-z3-v2-archive/paper/` (2 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
