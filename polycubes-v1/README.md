# An upper bound of order (2d-3)e + O(1/d) for the growth constant of polycubes, with explicit lower bounds for site percolation

- **DOI:** [10.5281/zenodo.24986327](https://doi.org/10.5281/zenodo.24986327) (this version; concept DOI for all versions: [10.5281/zenodo.24986326](https://doi.org/10.5281/zenodo.24986326))
- **Zenodo record:** https://zenodo.org/records/24986327
- **Version:** 1, published 2026-12-08
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

Let λd be the growth constant of d-dimensional polycubes (site animals of Zd). We prove λd ≤ (2d−3)e + 3e/(2d) and λd ≤ (2d−3)e + 53e/(48d) + 15e/(4d²) for every d ≥ 2; with exact certificates in low dimensions these give λd ≤ (2d−3)e + 7e/(5d) for every d ≥ 2. With the lower bound λd ≥ 2de − 3e + O(1/d) of Georgakopoulos and Panagiotis this gives λd = (2d−3)e + O(1/d), the constant term conjectured by Barequet, Barequet and Rote. For 2 ≤ d ≤ 12 we also give exact rational certificates. A larger exclusion window, with exact certificates, gives λ3 ≤ 9.2620, λ4 ≤ 14.3944 and λ5 ≤ 19.6531.

The same slot sets give pcsite(Zd) ≥ 1/(2d − 5/2 + 9/(5d)) for every d ≥ 2, and pcsite(Zd) ≥ 1/(2d − 5/2 + 6/(5d)) for every d ≥ 28. These match the first two terms of the expansion pcsite = (2d)−1 + (5/2)(2d)−2 + O((2d)−3) of Heydenreich and Matzke, with an explicit error term valid in every dimension. With the polycube bounds and an inequality of Georgakopoulos and Panagiotis, pcsite(Zd) > 1/(2d − 5/2 + 29/(20d)) for every d ≥ 2 and > 1/(2d − 5/2 + 57/(50d)) for every d ≥ 253, and pcsite ≥ 0.25513, 0.17231, 0.12927 for d = 3, 4, 5.

Method: a polycube is encoded by its breadth-first spanning tree; besides the parent, the turn cell (Georgakopoulos–Panagiotis) and the corner cells of earlier perpendicular siblings are excluded from the child slots. The tree generating functions are bounded by a geometric supersolution; for all d at once the bound reduces to a Taylor expansion in 1/(2d) with a Cauchy remainder.

The proof is computer-assisted (exact rational arithmetic, and ball arithmetic for one circle bound). Every machine step was checked by at least two independently written programs, and a further program checked the encoding by brute force on all polycubes up to n = 14 (d = 2), 10 (d = 3), 8 (d = 4), 7 (d = 5) and 6 (d = 6). This work was carried out by the author together with AI systems (Anthropic's Claude); see the statement on the use of AI in the paper. It has not yet been refereed. The archive polycubes-archive.zip contains the programs, the certificates, the logs and REPRODUCE.md.

Prior work: Klarner; Eden; Klarner and Rivest; Barequet, Barequet and Rote; Barequet and Shalah; Georgakopoulos and Panagiotis; Mejía Miranda and Slade; Gaunt and Peard; Luther and Mertens; Bui; Huang et al.; Heydenreich and Matzke; Ashton.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `polycubes.pdf` | 381949 | `c1a1533b858d97c12a7c377bd215e2e8` | `paper/polycubes.pdf` (identical file) |
| `polycubes-archive.zip` | 1095109 | `b9f9f09f74a8056027e6cefa76eb4424` | unpacked into `polycubes-archive/` (180 files) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `polycubes-archive/JOURNAL.md` (1 file)
- `polycubes-archive/notes/` (15 files)
- `polycubes-archive/paper/` (2 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
