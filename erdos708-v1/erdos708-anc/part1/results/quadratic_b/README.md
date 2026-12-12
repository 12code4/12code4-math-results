# results/quadratic_b

Outputs of the programs in `quadratic_b/` for Section 7 of the paper. Exact integer / Fraction
arithmetic throughout. Machine: a 4-core cloud container, Python 3.13. Each run took under 75 s.

| file | command (in quadratic_b/) | range, method |
|---|---|---|
| c3_constants.txt | `python3 c3_constants.py` | constants of Lemma C3, exact rationals |
| c3_lown_15_80.txt | `python3 c3_lown.py 15 80` | Lemma C3 for n = 15..80: rational bounds at R0(n), exact Q_d at every M in [n², R0²) |
| c3_refined_9_31.txt | `python3 c3_refined.py 9 31` | refined condition Q'_d at every (M, d) where Q_d fails, M in [n², R0²); 0.5 s |
| triple_cases_z150.txt | `python3 triple_cases.py 150` | exact case infima of the three-value lemma; 1 s |
