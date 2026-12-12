# Code and certificates for "Exactly certified upper bounds for self-avoiding-walk connective constants from policy-iterated memory automata"

Juan Hernandez (Independent researcher, 12code4; ORCID https://orcid.org/0009-0005-0430-0267), 2026.

This archive holds what a reader needs to reproduce the four bounds of the paper:

| lattice | memory k | certified μ ≤ (exact) | decimal, rounded up |
|---|---|---|---|
| Z³ | 16 | 98827533296/20900728509 | 4.7284252917 |
| Z⁴ | 14 | 3217524835929/473026380730 | 6.8019987194 |
| Z⁵ | 14 | 5831227420630/658814640981 | 8.8510896054 |
| triangular | 16 | 5886719893/1393113961 | 4.2255838775 |

## Contents

- `code/pt_auto.c`: the program that produced the bounds (C, OpenMP).
- `code/independent/`: a separately written re-implementation (`auto_c.c`, with a Python reference `auto_ref.py`), an exact checker for a dumped matrix and vector (`check_dump.py`), and a brute-force SAW counter (`enum_saw.c`).
- `logs/production/`: the original production logs (GitHub Actions, 2 cores, 7 GB).
- `logs/rerun/`: a re-run of the four bounds with the archived `pt_auto.c` (2026-11-27, 4 cores, 15 GB; about 8 min in total), giving the same four fractions and state counts.
- `logs/independent/`: logs of the independent re-implementation (`c_*.txt`), the exact check of the Z⁴ dump (`pycheck_z4k14.txt`), the reproduction of Pönitz–Tittmann 2000 Table 2 (`c_pt_table.txt`) and the brute-force counts (`enum_*.txt`). One scratch path in `c_z4k14.txt` is shortened to `<scratch>/`.
- `MANIFEST.sha256`: hashes of every file.

## Reproduce

```
gcc -O2 -fopenmp -o pt_auto code/pt_auto.c -lm
PT_POLICY=3 ./pt_auto zd 3 16     # about 3 min, about 1.1 GB
PT_POLICY=3 ./pt_auto zd 4 14
PT_POLICY=3 ./pt_auto zd 5 14
PT_POLICY=3 ./pt_auto tri 16
```

Each run prints the state count, walk counts a_n (compare with the known c_n), the policy rounds, and a final line `certified mu <= p/q = d (rounded up)`, where p/q = max_s (Mx)_s/x_s is computed exactly in 128-bit integers.

Independent check:

```
gcc -O2 -o auto_c code/independent/auto_c.c -lm
./auto_c zd 3 16 3 - 98827533296/20900728509
./auto_c tri 16 3 - 5886719893/1393113961
```

## Provenance

The production logs name lab commit 9ce8b70 of a private repository whose history was later rewritten, so that commit is not available. The archived `pt_auto.c` is the current version; `logs/rerun/` shows that it gives the same four fractions.

## AI use

The code, the independent re-implementation and the paper's first draft were written by AI systems (Anthropic's Claude and Google's Gemini). All checks described here were made by AI systems.

## Licence

Code in `code/`: MIT licence (`LICENSE-MIT`). Logs and data in `logs/`: Creative Commons Attribution 4.0 International (CC BY 4.0, `LICENSE-CC-BY-4.0`).

Contact: one@12code4.com
