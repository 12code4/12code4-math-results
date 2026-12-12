# A diagonal transfer-matrix upper bound for the hard-core entropy of Z^3

- **DOI:** [10.5281/zenodo.25114483](https://doi.org/10.5281/zenodo.25114483) (this version; concept DOI for all versions: [10.5281/zenodo.24859665](https://doi.org/10.5281/zenodo.24859665))
- **Zenodo record:** https://zenodo.org/records/25114483
- **Version:** 2, published 2026-12-12
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

Let κ₃ be the growth constant of the number of independent sets of Z³ (the hard-core lattice gas at activity 1, equivalently the capacity of the three-dimensional (0,1) run-length-limited constraint). We prove κ₃ ≤ 1.4373582; version 1 gave κ₃ ≤ 1.4374413.

Method: transfer matrices along the diagonal planes x − y = const of a tube periodic in the directions (1,1,0) and (0,0,1), possibly with a helical twist. A layer splits into independent cycles along the z-axis and has about 1.405^A states for cross-section area A, against about 1.503^A for a layer of the axis-parallel torus. For every rank-two diagonal period lattice Γ(a,B,c) with B even, κ₃^(2aB) ≤ λ_max(M_c M_cᵀ); for twisted tubes this follows from Ruozzi's cover inequality for log-supermodular models (for 2-covers also Csikvári, arXiv:1612.01295, Thm. 6.4). The helical tube (a,B,c) = (7,6,3), with rotation symmetry compression, gives κ₃ ≤ 1.4373581022; the tube (5,8,2) gives κ₃ ≤ 1.4374312132.

Each largest eigenvalue is bounded by a Collatz–Wielandt certificate computed with upward rounding and recomputed by an independently written program in exact integer arithmetic; test vectors, exact certificates and programs are included. This work was carried out by the author together with AI systems (Anthropic's Claude); see the statement on the use of AI in the paper. It has not yet been refereed.

Other work credited in the paper includes: Calkin and Wilf; Friedland; Friedland and Peled; Forchhammer; Forchhammer and Justesen; Nagy and Zeger; Friedland, Lundow and Markström (1.4365871627266 ≤ κ₃ ≤ 1.43781634614); Gamarnik and Katz; Gaunt; Butera and Pernici; Liang; Svoray; Schwartz and Vardy; Sabato and Molkaraie; Chan and Rechnitzer; He; Csikvári; Todo; Ruozzi; Lundow and Markström.

Files: kappa3-upper-v2.pdf; kappa3-v2-archive.zip (paper source for versions 1 and 2, all programs, results, exact certificates, logs, lab journal, notes, REPRODUCE.md, licences, MANIFEST.sha256); v76c3-it14.bin.gz (test vector for (7,6,3)); v58c2-packed.bin (test vector for (5,8,2), valid states only). Paper, results and data CC BY 4.0; source code MIT. Contact: one@12code4.com.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `kappa3-v2-archive.zip` | 774638 | `006a9839e2278c9c28f78dd39660ea62` | unpacked into `kappa3-v2-archive/` (62 files) |
| `kappa3-upper-v2.pdf` | 311524 | `10929083b4d243791487818bcd428905` | `paper/kappa3-upper-v2.pdf` (identical file) |
| `v76c3-it14.bin.gz` | 288012359 | `67e7477fc2c146ee0139cf8758ef1304` | on Zenodo only (over 100 MB): https://zenodo.org/records/25114483/files/v76c3-it14.bin.gz?download=1 |
| `v58c2-packed.bin` | 915304508 | `3269358d6dda2f9b468cd52a54315933` | on Zenodo only (over 100 MB): https://zenodo.org/records/25114483/files/v58c2-packed.bin?download=1 |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Large files kept on Zenodo

GitHub does not accept files over 100 MB, so these stay on Zenodo:

- `v76c3-it14.bin.gz` (288012359 bytes, md5 `67e7477fc2c146ee0139cf8758ef1304`): https://zenodo.org/records/25114483/files/v76c3-it14.bin.gz?download=1
- `v58c2-packed.bin` (915304508 bytes, md5 `3269358d6dda2f9b468cd52a54315933`): https://zenodo.org/records/25114483/files/v58c2-packed.bin?download=1

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `kappa3-v2-archive/JOURNAL.md` (1 file)
- `kappa3-v2-archive/STATUS.md` (1 file)
- `kappa3-v2-archive/notes/` (2 files)
- `kappa3-v2-archive/paper/` (4 files)
- `kappa3-v2-archive/results/referee-sym76c3-scratch/` (3 files)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
