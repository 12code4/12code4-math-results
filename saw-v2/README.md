# Certified bounds for self-avoiding-walk connective constants, with explicit two-sided bounds on Z^d in every dimension

- **DOI:** [10.5281/zenodo.24986341](https://doi.org/10.5281/zenodo.24986341) (this version; concept DOI for all versions: [10.5281/zenodo.24986340](https://doi.org/10.5281/zenodo.24986340))
- **Zenodo record:** https://zenodo.org/records/24986341
- **Version:** 2, published 2026-12-08
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

We prove certified upper and lower bounds for the connective constant μ of self-avoiding walks. On Zd, with t = 1/(2d), 2d−1−t−3t²−36t³ ≤ μ(Zd) ≤ 2d−1−t−3t²−16t³−102t⁴−729t⁵+35699t⁶ for every d ≥ 1, and −36 may be replaced by −19 for d ≥ 200, so (2d)³[μ(Zd) − (2d−1−t−3t²)] ∈ [−19, −16] for every d ≥ 200.

In fixed dimension: 4.638898933 ≤ μ(Z³) ≤ 4.7234085521; two-sided bounds on Z⁴, Z⁵, Z⁶ (6.762234806 ≤ μ(Z⁴) ≤ 6.7979512166, 8.835681188 ≤ μ(Z⁵) ≤ 8.8510896054, 10.877124711 ≤ μ(Z⁶) ≤ 10.8834976245); upper bounds on Zd for d ≤ 12; μ(Z²) ≥ 2.628119413; two-sided bounds on the triangular lattice (4.124341087 ≤ μ ≤ 4.2169077015) and on the Archimedean lattices 3⁴.6, 3³.4², 3².4.3.4, 3.4.6.4 and 4.6.12; an upper bound on 4.8² and a lower bound on the kagome lattice. Together they give μ(3⁴.6) < μ(3².4.3.4), and with Jensen's lower bound on 4.8² they give μ(4.6.12) < μ(4.8²).

Method: upper bounds from Pönitz–Tittmann memory automata with alternative transitions that forget only visited vertices, chosen by policy iteration and certified by integer Collatz–Wielandt vectors; in high dimension a formal Perron expansion of a transfer matrix affine in d gives a certificate for all large d at once. Lower bounds from Kesten's irreducible bridges at a single point in two dimensions, and in d ≥ 3 from the Hara–Slade–Sokal loop-erasure identity with a finite automaton, exact loop counts as polynomials in d and explicit Green-function bounds. Corollaries: explicit bounds on percolation thresholds, the Ising critical temperature and the strong spatial mixing threshold of the hard-core model on Zd.

Every bound is a rational number certified by exact rational arithmetic or rigorous interval or directed-rounding arithmetic. This work was done by the author together with AI systems (Anthropic's Claude; Google's Gemini); see the statement on the use of AI in the paper. It has not yet been refereed. This paper contains the results of the author's preprints 10.5281/zenodo.24624179 and 10.5281/zenodo.24625408.

Other work credited in the paper includes: Hammersley; Kesten; Fisher; Alm; Conway and Guttmann; Hara, Slade and Sokal; Hara and Slade; Noonan; Pönitz and Tittmann; Jensen; Guttmann, Parviainen and Rechnitzer; Alm (Archimedean and Laves lattices); Clisby, Liang and Slade; Graham; Duminil-Copin and Smirnov; Clisby; Couronné; Sinclair, Srivastava, Štefankovič and Yin; Owczarek and Prellberg; and the recent unrefereed work of Plánočka, Pinho, Numaro, Feng, Tomar, Qiu, Balllvin, two open pull requests to the open-math-agents registry, and a GitHub comment of 1 December 2026 giving μ(Z³) > 4.6310999 by essentially the loop-erasure method used here.

Files: saw-v2.pdf; saw-v2-archive.zip (paper source, programs, two-dimensional certificates, logs, lab journal, REPRODUCE.md, SHA256SUMS, and LARGE-FILES.md with the hashes of the certificate vectors of the three largest upper bounds, about 4.3 GB, which will be deposited separately); saw-v2-theoremH-d3.zip and saw-v2-theoremH-d4-d6.zip (lower-bound certificates on Z³–Z⁶).

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `saw-v2-theoremH-d4-d6.zip` | 41825902 | `dccec9586e776069079bc9a80d3f710d` | unpacked into `saw-v2-theoremH-d4-d6/` (16 files) |
| `saw-v2-theoremH-d3.zip` | 83490396 | `4dc3ca8dba88497762bee89003bb5b44` | unpacked into `saw-v2-theoremH-d3/` (6 files) |
| `saw-v2.pdf` | 560650 | `6ce0b677469c435c7abdbb6aefe35b48` | `paper/saw-v2.pdf` (identical file) |
| `saw-v2-archive.zip` | 13510778 | `6b3fc7f4a66f3d3e18d7aa9419f4a7ae` | unpacked into `saw-v2-archive/` (1587 files) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `saw-v2-archive/JOURNAL.md` (1 file)
- `saw-v2-archive/STATUS.md` (1 file)
- `saw-v2-archive/notes/` (53 files)
- `saw-v2-archive/paper/` (2 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
