# Recency-frame kill rule on Z⁴, Z⁵, Z⁶ (lead, 2026-12-07)

Thread claude/project-thread-2jbgwe. Cloud container (4 cores, 15 GB). Nothing ran on the owner's PC.
Status: **two independent program chains with independent P_d; fresh AI referee 13 HOLDS** (see the end). AI referees only; no human referee yet.

## Rule and program
- Rule: recency-frame rule of `notes/kill-rule-zd.md` §5 (certain kills, Lemma 5.4′, Cor C), with **one rank per position** of the recency list (`src/pt_kill3d.c`, generalising `pt_kill3r.c`, which shares F3/B3 ranks for k ≥ 3).
- Rank string `KILLRD` = 4d+1 integers: turn block `S F2 B2 … Fd Bd U` (2d entries), straight block `S F2 B2 … Fd Bd O P` (2d+1 entries). Same layout as the checker's `zdcommon.h`.
- Ranks chosen by search (`results/zd-recency-2026-12-07-logs/`: `search.py` exhaustive one-block permutations, `local.py` insertion-move local search; objective = exact Collatz–Wielandt growth bound of the pruned automaton). S is placed on top (9 or 19, the value does not matter once it is the largest). [heuristic: search only; it chooses the rule, it proves nothing]
- Trimming K (memory), lumping by B_d as in `pt_kill3r.c`. Build: `gcc -O2 -fopenmp -o pk3d src/pt_kill3d.c -lm`; `KILLRD="…" DUMP=file pk3d zd d K`.
- Per-node bounds: `src/ssm/xi_bounds.py` (ξ_q(d), interval arithmetic), P_1 = its d = 1 value, P_d = ⌈1.00002 · max_{k ≤ d} P^ξ_k⌉ for d ≥ 2, last value repeated for the root. These P_d are **also bounded rigorously by the checker's independent Arb branch and bound** (`src/indep/zd_check/psi_bounds.py`, Lemma 3.2, tolerance 2·10⁻⁶): every psi_bounds value is ≤ the P_d used (files `psiP-*.txt`). The lead's own family check (`src/ssm/sym_check.py`, families j = 1..2d−2) passes for all three (second confirmation).
- Certificate: `src/w_check.c` WCERT (exact u128 check of P_{deg s}(M′x)_s ≤ (2⁴⁰ − 2²⁰)x_s on all states).

## Results

| | Z⁴ | Z⁵ | Z⁶ |
|---|---|---|---|
| KILLRD | `9 0 1 6 2 3 4 5  9 0 1 5 6 2 3 4 0` | `9 0 1 7 8 2 3 4 5 6  9 0 1 7 8 2 6 3 4 5 0` | `19 0 10 9 1 2 8 3 4 5 6 7  19 0 10 8 9 1 7 2 3 4 5 6 0` |
| K | 16 | 14 | 14 |
| states / transitions (distinct pairs) | 57,807,058 / 320,132,342 | 3,964,560 / 27,382,155 | 4,360,800 / 33,137,172 |
| degree histogram | 0:752 1:28963 2:329403 3:1887371 4:6327767 5:14820487 6:22512243 7:11900071 8:1 | 3:1641 4:22490 5:130579 6:426784 7:1015822 8:1569825 9:797418 10:1 | 5:1025 6:18692 7:120438 8:421404 9:1151655 10:1791403 11:856182 12:1 |
| growth (exact CW, K = 14) | 6.3594009944 (K = 12: 6.3899837622) | 8.3995664604 at the start string; K = 12: 8.4373002968 for the final string | K = 12: 10.4873421542 |
| float λ* (WSCAN, heuristic) | K = 14: 0.55411 at q 1.86; K = 16: > 0.556 | 0.39199 at q 1.90 | 0.30296 at q 1.92 |
| (λ, q) certified | **(139/250 = 0.556, 93/50)** | **(783/2000 = 0.3915, 19/10)** | **(121/400 = 0.3025, 48/25)** |
| float ρ(diag(P/2⁴⁰)M′) | 0.999806585 | 0.998967731 | 0.998697162 |
| exact WCERT | **PASS** | **PASS** | **PASS** |
| control | λ = 0.5565: fails (checker, exact lower bound ρ ≥ 1.000491) | λ = 0.3925: float ρ 1.001103, FAIL | λ = 0.3035: float ρ 1.001562, FAIL |
| previous (two-step rule, K = 14) | 0.540 | 0.382 | 0.296 |
| SSSY (connective constant) | 0.508 | 0.367 | 0.288 |

P files: `Pz4-556.txt`, `Pz5-3915.txt`, `Pz6-3025.txt` (P_1 … P_{2d}).

## Spec for an independent check
`src/indep/zd_check/runcheck.sh tag d K "ranks" lam q lam_control nbrute` takes exactly these rank strings (4d+1 integers, same layout). Expected: same states/transitions/histogram; certificate PASS at (λ, q) above with the checker's own P_d; control fails; brute-force u_n = a_n and a_n ≥ c_n with 0 soundness violations (equality a_n = c_n is NOT expected for this rule class: trimming drops contexts, notes §5; referee 13 found a_10 > c_10 on Z⁴ and a_9 > c_9 on Z⁵, with u_n = c_n at K = 18 for Z⁵); `test_ctx` (certain-kill table vs real histories) for the three rank strings.

## Independent check and referee (15:00 UTC)
`results/indep-zd-recency-check-2026-12-07.md`, `notes/referee-13-zd-recency.md`: same states, transitions and degree histograms; exact certificates PASS with the checker's own Arb P_d (max ratios 0.999787163 / 0.998948183 / 0.998677471); controls fail with exact lower bounds; brute force 0 violations (Z⁴ n ≤ 10, Z⁵ n ≤ 9, Z⁶ n ≤ 8, plus K = 4, 6, 8 and 20,000 random walks of length ≤ 500 per case); test_ctx 0 soundness and 0 exactness failures. Referee verdict: rule valid for [HC] Thm 2.3 for every d ≥ 3; certain-kill test sound incl. j = 1 and trimming; Lemma T; B_d lumping; Cor C: all HOLD, no gap.
Lead's own family check (`sym_check.py`) for Z⁴: all six families PASS (`fam-z4-556-j*.log`). Z⁵/Z⁶: all 18 families PASS (finished 16:45 UTC; `fam-z5-3915-j*.log`, `fam-z6-3025-j*.log`).

## Tags
- Z⁴ λ ≤ 0.556, Z⁵ λ ≤ 0.3915, Z⁶ λ ≤ 0.3025: **[verified: two independent program chains with independent P_d; covering lemma holds for all d ≥ 3 per referee 13]**. AI referees only.
