# Exactly certified upper bounds for self-avoiding-walk connective constants from policy-iterated memory automata

- **DOI:** [10.5281/zenodo.24624179](https://doi.org/10.5281/zenodo.24624179) (this version; concept DOI for all versions: [10.5281/zenodo.24624178](https://doi.org/10.5281/zenodo.24624178))
- **Zenodo record:** https://zenodo.org/records/24624179
- **Version:** 1, published 2026-11-28
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

We prove μ(Z³) ≤ 4.7284252917, μ(Z⁴) ≤ 6.8019987194, μ(Z⁵) ≤ 8.8510896054 and μ(3⁶) ≤ 4.2255838775 for the connective constant of self-avoiding walks on the hypercubic lattices and the triangular lattice, improving the bounds 4.7387, 6.8040, 8.8602 of Pönitz and Tittmann and 4.251419 of Alm. The automaton is the Pönitz–Tittmann finite-memory automaton, enlarged by alternative transitions that forget additional visited vertices and chosen by Couronné's greedy policy iteration. Because every alternative only forgets visited vertices, every choice gives a valid bound, by a three-line lemma that uses no topology. The spectral radius of the final automaton is certified exactly by an integer Collatz–Wielandt vector, so each bound is a rational number p/q obtained by exact integer arithmetic.

Files: the preprint (PDF), and a zip with the source code, run logs, certificate data and an independent re-implementation that reproduces all four fractions.

Use of AI: this work was done with AI systems (Anthropic's Claude and Google's Gemini), which wrote the code, the proofs and the first draft, and ran the checks described in the paper. The author has reviewed the proofs and checked the computations independently, and found no errors. No outside expert has refereed the work yet.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `saw-automata-code-and-certificates.zip` | 32266 | `b3e60019ad5acb57dc1a5417cdc4a943` | unpacked into `saw-automata-code-and-certificates/` (20 files) |
| `Hernandez-2026-SAW-upper-bounds.pdf` | 282474 | `d7d553df68f4560decdd23a80106d7e8` | `paper/Hernandez-2026-SAW-upper-bounds.pdf` (identical file) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `saw-automata-code-and-certificates/.zenodo.json` (1 file)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
