# Certified bounds for the ice model on Z^3 and Z^4

- **DOI:** [10.5281/zenodo.25140792](https://doi.org/10.5281/zenodo.25140792) (this version; concept DOI for all versions: [10.5281/zenodo.24873313](https://doi.org/10.5281/zenodo.24873313))
- **Zenodo record:** https://zenodo.org/records/25140792
- **Version:** 3, published 2026-12-13
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

Let W be the growth constant of the number of Eulerian orientations of the simple cubic lattice Z3, that is, of orientations with three incoming and three outgoing edges at every vertex (the three-dimensional ice-type model); numerically W ≈ 2.5224. We prove 2.5206863 ≤ W ≤ 2.5399592517.

Version 3 adds the four-dimensional hypercubic lattice Z4, with four incoming and four outgoing edges at every vertex. Writing W4 for its growth constant, we prove W4 ≤ 4.4617572824. The same 2-lift argument, extended to admissible quotients of Z4, shows that the 19th root of the top eigenvalue of the layer transfer matrix for the 19-site cross-section Z3/⟨(19,0,0),(3,1,0),(7,0,1)⟩ (219 states) is an upper bound for W4; this eigenvalue is certified by a Collatz–Wielandt test vector, checked by three independently written programs, two of them in exact integer arithmetic. The paper also gives the bounds from three other cross-sections. For comparison, Schrijver's lower bound for regular graphs gives W4 ≥ 70/16 = 4.375, and Las Vergnas's bound gives W4 < 5.350.

Upper bound: by the 2-cover inequality of Csikvári and Imolay and the limit theorem of Bencs, Borbényi and Csikvári, the n-th root of the top eigenvalue of every layer transfer matrix of Z3 whose cross-section has n sites and both sides at least 3 is an upper bound for W, and the same holds for twisted cross-sections Z2/Λ when Λ has no nonzero vector of ℓ1-norm at most 2. Certifying this eigenvalue for the 24-site twisted cross-section ⟨(4,0),(2,6)⟩ gives W ≤ 2.5399592517; the 4×6 cross-section gives W ≤ 2.5399989357, and version 1 gave W ≤ 2.5442156672 from 4×5. Lower bound: applying the ratio inequality of Friedland and Peled twice, with transfer matrices with free (dangling-edge) boundaries and a reflection step for a thin slab, and certifying three spectral radii in exact integer arithmetic, gives W ≥ 2.5206863. For comparison, Las Vergnas's bound for regular graphs gives W ≤ 2.982, and Srimani, Verstraëte and Yang's lower bound for regular graphs evaluates to 2.51675 for cubic tori.

Every bound is a rational number certified by Collatz–Wielandt test vectors evaluated in exact integer arithmetic (and, for the upper bounds, also with directed rounding); test vectors, exact certificates and programs are included. This work was carried out by the author together with AI systems (Anthropic's Claude); see the statement on the use of AI in the paper. It has not yet been refereed.

Other work credited in the paper includes: Pauling; Lieb; Schrijver; Las Vergnas; Isaev, McKay and Zhang; Srimani, Verstraëte and Yang; Csikvári and Imolay; Bencs, Borbényi and Csikvári; Friedland and Peled; Friedland; Calkin and Wilf; Ciucu; Lundow; He; Chen and Ran; Canals; and an online manuscript on ice I by the GitHub user SUPERkelesss.

Files: ice-z3-z4-v3.pdf (paper); ice-z3-z4-v3.tex (paper source); ice-z4-archive.zip (Z4 programs, outputs, lab journal, referee report and scripts, README); ice-z4-vector-19_3_1_7_0_1.u64.gz (test vector for the Z4 bound); ice-z4-vector-19_3_1_5_0_1.u64.gz and ice-z4-vectors-n17.zip (test vectors for the other Z4 cross-sections in the paper); ice-z3-v2-archive.zip (version 2 paper source, all Z3 programs, outputs, small vectors, logs, lab journal, referee notes, REPRODUCE.md, SHA256SUMS); ice-z3-v2-twisted-vectors.zip (Theorem 1); ice-z3-v2-4x6-vectors.zip; ice-z3-v2-lower-vectors.zip (Z3 lower bound).

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `ice-z4-vector-19_3_1_7_0_1.u64.gz` | 2490677 | `eb18a9196d16d180e59c6fdd9cb6be80` | `ice-z4-vectors/` (identical file) |
| `ice-z4-vectors-n17.zip` | 806798 | `afb7a9d60550d9df2d4274c057addf56` | unpacked into `ice-z4-vectors-n17/` (2 files) |
| `ice-z3-v2-archive.zip` | 6202107 | `02b3a90a05309875149ec5dd27eb4931` | identical to the version 2 file (same md5); see [`../ice-3d-v2/`](../ice-3d-v2/) |
| `ice-z3-v2-twisted-vectors.zip` | 51573368 | `badf3b4b3ea80bca4346d53e7c6e50de` | identical to the version 2 file (same md5); see [`../ice-3d-v2/`](../ice-3d-v2/) |
| `ice-z3-v2-4x6-vectors.zip` | 51733949 | `14745988da87438a9e9dc9795c19615f` | identical to the version 2 file (same md5); see [`../ice-3d-v2/`](../ice-3d-v2/) |
| `ice-z3-v2-lower-vectors.zip` | 130630457 | `50e78fbcfdb1ea8f9343cb9c1c7f4114` | identical to the version 2 file (same md5); see [`../ice-3d-v2/`](../ice-3d-v2/); over 100 MB, on Zenodo only: https://zenodo.org/records/25140792/files/ice-z3-v2-lower-vectors.zip?download=1 |
| `ice-z4-vector-19_3_1_5_0_1.u64.gz` | 2576855 | `95c4c2cf91fc92ef8ddc97c2502679bb` | `ice-z4-vectors/` (identical file) |
| `ice-z3-z4-v3.tex` | 46164 | `c93a53e14ad26bb916c6ab274c2d7ec1` | not copied (LaTeX source of the paper); on Zenodo |
| `ice-z4-archive.zip` | 138844 | `f17b3a2c8cd8d34bbaa4aef7b2f6adf8` | unpacked into `ice-z4-archive/` (95 files) |
| `ice-z3-z4-v3.pdf` | 321426 | `b3806393976421bae14ff0e63ccfeec1` | `paper/ice-z3-z4-v3.pdf` (identical file) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Files shared with version 2

Version 3 republishes the four Z³ files of version 2 unchanged (same md5), so they are not repeated here: the archive and the twisted and 4×6 vectors are unpacked in [`../ice-3d-v2/`](../ice-3d-v2/), and the lower-bound vectors (over 100 MB) stay on Zenodo. This folder holds what is new in version 3: the paper, the Z⁴ archive and the Z⁴ vectors.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `ice-z4-archive/JOURNAL.md` (1 file)
- `ice-z4-archive/notes/` (1 file)
- `ice-z4-archive/paper-v3.tex` (1 file)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
