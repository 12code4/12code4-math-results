# Irreducible bridges evaluated at a point: certified lower bounds for self-avoiding-walk connective constants on the square, triangular, kagome and five other Archimedean lattices

- **DOI:** [10.5281/zenodo.24625408](https://doi.org/10.5281/zenodo.24625408) (this version; concept DOI for all versions: [10.5281/zenodo.24625407](https://doi.org/10.5281/zenodo.24625407))
- **Zenodo record:** https://zenodo.org/records/24625408
- **Version:** 1, published 2026-11-28
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

We give certified lower bounds for the connective constant μ of self-avoiding walks on several two-dimensional lattices, including μ(Z²) ≥ 2.628119413, μ(3⁶) ≥ 4.124341087 (triangular), μ(3.6.3.6) ≥ 2.550092478 (kagome) and μ(4.6.12) ≥ 1.783538885, with further bounds for the 3⁴.6, 3³.4², 3².4.3.4 and 3.4.6.4 lattices. The method is Kesten's irreducible-bridge criterion, as in Conway–Guttmann and Jensen, with three changes. Each span generating function is evaluated at a single point by iterating a strip transfer matrix, so there is no truncation in walk length. Height tails are bounded by an eigenvector-free row-ratio lemma. The top span is needed only from below and may be truncated arbitrarily. On a general periodic graph the same scheme runs with a class-to-class matrix of irreducible bridges. All floating-point work is done under directed rounding and is followed by a check in exact rational arithmetic; each bound comes with a certificate file that a standard-library script re-checks in seconds to minutes.

Files: the preprint (PDF, CC BY 4.0) and an archive with the nine certificate files, the exact checkers and the C generators (code under MIT, certificates and logs under CC BY 4.0). Upper bounds for several of the same lattices: doi:10.5281/zenodo.24624179.

Statement on the use of AI: This work was carried out by the author together with AI systems. Anthropic's Claude proposed and wrote the code, the proofs and the first draft of this text, and also served as adversarial internal referee. Google's Gemini, through its Jules agent, ran the second, byte-identical span-17 computation for Z² on a separate machine. All checks described in this paper were run by AI systems. No human has refereed this work yet, the author included. The author takes responsibility for the content.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `Hernandez-2026-SAW-lower-bounds-bridges.pdf` | 330102 | `65d95661fd2cd4c7223cb4600ea12873` | `paper/Hernandez-2026-SAW-lower-bounds-bridges.pdf` (identical file) |
| `saw-bridges-code-and-certificates.zip` | 194851 | `a82ef2b8d1c0d31c7fd950175fd277fd` | unpacked into `saw-bridges-code-and-certificates/` (69 files) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
