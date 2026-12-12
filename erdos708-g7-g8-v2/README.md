# An independent, computer-assisted proof of g(7) = 9 for Erdős Problem #708, and g(8) = 11

- **DOI:** [10.5281/zenodo.24637974](https://doi.org/10.5281/zenodo.24637974) (this version; concept DOI for all versions: [10.5281/zenodo.24624843](https://doi.org/10.5281/zenodo.24624843))
- **Zenodo record:** https://zenodo.org/records/24637974
- **Version:** 2.0, published 2026-12-06
- **Author:** Hernandez, Juan
- **Licence on Zenodo:** CC BY 4.0

## Abstract (from the Zenodo record)

For a set A of n distinct integers at least 2 with M = max A, and a block I of M consecutive positive integers, let h(A, I) be the least size of B ⊆ I with ∏A dividing ∏B, and g(n) = sup h(A, I) (Erdős Problem #708). We give an independent, computer-assisted proof that g(7) = 9, by a normal form for hypothetical 7-sets with h ≥ 10, a valuation-capped dynamic programme bounding h on every window at once, a finite type version of that programme uniform in M, and per-M searches below explicit thresholds. We then show that g(7) = 9 implies g(8) = 11, via a relay theorem and a finite check of 6072 sets, a different route from Denis Paliy's proof of g(8) = 11.

Version 2 adds Appendix A, our own proofs of g(1), ..., g(6) (complete for n ≤ 4 and n = 6; a structured outline for n = 5, with the full case analysis in the archive), so the paper no longer depends on other groups' proofs of the small values. The values themselves are due to Erdős and Surányi, Tripodo, Bergström, Paliy and nil-commits, credited in Appendix A. It includes a shorter route to g(6) ≤ 8, and the author has read it and found no problems. The proof of g(7) = 9 and g(8) = 11 is unchanged.

The proof is computer-assisted and was developed with Claude (Anthropic) agents under the author's direction. Every lemma was refereed by further AI agents, and the computations were reproduced by independently written programs; for 99 ≤ M ≤ 124 these re-decided all 44,522 window bounds of the finite check, and all agree. The core elementary lemmas are formalised in Lean 4.

Prior work: Erdős and Surányi (g(3) = 4). J. Tripodo (g(4) = 5, g(5) = 6, with Lean), C. Bergström (g(4..6), g(7) ≥ 9, g(8) ≥ 11) and nil-commits (Lean, g(1..6)). The earliest public proof of g(7) = 9 we found is Denis Paliy's (GitHub DenisUkranian, 24 November 2026), together with g(8) = 11 and 12 ≤ g(9) ≤ 13; Qingzhen Hu gave another proof of g(7) = 9 on 26 November 2026, and ours came after both. Scott Schubr shows that twelve elements suffice for n = 9 when M ≥ 64680, assuming g(7) ≤ 9. For general n: h ≤ 2n for M ≥ 8n³ (Haoyu Chen), M ≥ 16n² (Ziming Wang), M ≥ (n+3)² with n ≥ 10⁶ (Hu), and h ≤ 2n − 1 near n² for large n (Paliy); linear upper bounds by Chen, Bergström, nil-commits, Tripodo, Paliy, H. Huang and C. Backman; posted arguments for (2+o(1))n by begcdn and Chen Zhisui; g(n) ≤ 2n for n ≤ 24 (AlphaChad5000); lower bounds near 2n − √(6n) by M. Workman, erdos-sweep and S. Keerthan, Paliy with redlydi, and Chen Zhisui. The paper's prior-work section gives the references and credits for methods.

## Files published on Zenodo and where they are here

| Zenodo file | Size (bytes) | md5 | Here |
|---|---:|---|---|
| `g7-archive-part2-partA-results.zip` | 8390394 | `4d1e2107f3490c9a82bd6271628f2505` | unpacked into `g7-archive-part2-partA-results/` (67 files) |
| `g7-archive-part4-refereeB-results.zip` | 5627189 | `846e51c452bd8ac275b3750724bb7902` | unpacked into `g7-archive-part4-refereeB-results/` (14 files) |
| `g7-archive-part3-low-range-results.zip` | 8832456 | `3f1df94e1e7e4c360f2eb2065f1939ef` | unpacked into `g7-archive-part3-low-range-results/` (154 files) |
| `main.pdf` | 466525 | `ebd0d1039a39f9f2f9bd4b7a8ae4b18b` | `paper/main.pdf` (identical file) |
| `g7-archive-part1-main.zip` | 8620530 | `9953c9f4552d4a813db9980ac290a5fa` | unpacked into `g7-archive-part1-main/` (606 files) |

Everything in this folder was taken from the published Zenodo files listed above, and each download was checked against the md5 Zenodo gives. Files inside an archive can be checked against the archive's own `MANIFEST.sha256` or `SHA256SUMS` where it has one; those lists also name the files left out below.

## Left out of this folder (still in the Zenodo archive)

This repository holds the checker code and certificates. Working notes, journals, status files, drafts, scratch folders and paper sources were left out:

- `g7-archive-part1-main/lab/notes/` (53 files)
- `g7-archive-part1-main/verification/lean/STATUS.md` (1 file)

## Licence

Code in this folder: MIT (see `/LICENSE`). Text, the paper and data: CC BY 4.0 (see `/LICENSE-CC-BY-4.0`), as on Zenodo. Licence files that came inside the published archive are kept as they are.
