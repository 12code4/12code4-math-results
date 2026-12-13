# A lower bound for the critical probability of oriented site percolation on Z²

- **DOI:** [10.5281/zenodo.25140866](https://doi.org/10.5281/zenodo.25140866) (this version; concept DOI for all versions: [10.5281/zenodo.25140865](https://doi.org/10.5281/zenodo.25140865))
- **Zenodo record:** https://zenodo.org/records/25140866
- **Version:** 1, published 2026-12-13
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For oriented site percolation on Z² we prove p_c ≥ 45781/2¹⁶ = 0.6985626…. The proof follows the right-edge method of Belitsky and Ritchie: the right edge of the process started from a half-line is dominated by a Markov chain that keeps a window of k = 22 sites exactly and treats all sites further to the left as occupied. An integer potential on the 2²¹ window states certifies that this chain has negative drift, and the drift bound is checked rigorously in integer arithmetic by two independently written programs, the second of which also computes its exact maximum.

This work was carried out by the author together with AI systems (Anthropic's Claude); see the acknowledgements in the paper. It has not yet been refereed.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `oriented-site-percolation.pdf` | 334408 | `a76d9d5251c44258e6ff5a371af1f7b1` | `paper/oriented-site-percolation.pdf` (identical file) |
| `oriented-site-archive.zip` | 1576633 | `61517260d024eab03b7fe68ac982cea2` | unpacked into `oriented-site/` (34 files; 32 here) |
| `oriented-site-percolation.tex` | 21692 | `8b8239587489cccc30c3fade77f65bed` | not copied (LaTeX source of the paper); on Zenodo |

Everything in this folder was taken from the published Zenodo files listed above and checked against the md5 Zenodo gives.

## Code and certificates

- `oriented-site/src/`: the first program (window chain, value iteration, integer certifier, threshold search, certificate maker).
- `oriented-site/check2/`: the second, independently written program and its report; `python3 run_all.py` checks all three certificates (about one minute for k = 22).
- `oriented-site/results/`: the certificates `cert_k{18,20,22}_a*.npz` and run logs.
- `oriented-site/referee/`: an independent check of the proofs and the code, with its scripts.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes and paper sources were left out:

- `oriented-site/JOURNAL.md` (lab journal)
- `oriented-site/paper.tex` (paper source; also a separate file of the record)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
