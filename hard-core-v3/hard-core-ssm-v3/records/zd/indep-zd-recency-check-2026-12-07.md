# Independent re-run: recency-frame rule (one rank per position) on Z⁴, Z⁵, Z⁶, 2026-12-07

Checker session 13 (Claude, cloud container; written incrementally). Referee report on the mathematics: `notes/referee-13-zd-recency.md`.

**Independence.** Programs: the earlier checker's chain `src/indep/zd_check/` (zdaut.c, cert.c, brute.c, psi_bounds.py, test_ctx.c), written from the mathematics only (see `results/indep-zd-check-2026-12-07.md`). Rebuilt here from source (`gcc -O2 -fopenmp … -lm`; the binaries left in the directory were plain `-O2` builds of the same sources and were replaced). Not opened before my own numbers were in: the lead's programs (`src/pt_kill3d.c`, `pt_kill3r.c`, `w_check.c`, `src/ssm/*`) and the lead's logs in `results/zd-recency-2026-12-07-logs/`. Targets taken only from `results/zd-recency-2026-12-07.md`. Afterwards I opened only the lead's three P files (comparison below) and the certain-kill part of `pt_kill3d.c` (referee report §7).

**Machine.** Cloud container, Intel Xeon @ 2.30 GHz, 4 cores (≤ 2 threads used by me; the lead used the others), 15 GB; gcc 13.3.0; Python 3, python-flint 0.9.0 (Arb, 80 bits). Repo at commit f8ff55fa (branch claude/project-thread-2jbgwe). Nothing ran on the owner's PC.

**Command.** `src/indep/zd_check/runcheck.sh tag d K "ranks" lam q lam_control nbrute`; logs `src/indep/zd_check/logs/C-<tag>-*.log`; my P files `src/indep/zd_check/logs/P-C-<tag>[-control].txt` (moved there from `out/`). My P_d come from the checker's own `psi_bounds.py` (Arb branch and bound on the [HC] Lemma 3.2 families, relative tolerance 10⁻⁶; α(1) closed form), not from the lead's P files. Dumps in `out/` deleted after use (mine, and the earlier checker's six scratch dumps from the morning; all gitignored).

## Summary (verdicts)

| | Z⁴ (K = 16, λ = 139/250) | Z⁵ (K = 14, λ = 783/2000) | Z⁶ (K = 14, λ = 121/400) |
|---|---|---|---|
| states / distinct pairs / degree histogram | agree exactly | agree exactly | agree exactly |
| certificate with my own P_d (exact u128) | **PASS**, 0.999787163 | **PASS**, 0.998948183 | **PASS**, 0.998677471 |
| control | 0.5565 fails (ρ ≥ 1.000491) | 0.3925 fails (ρ ≥ 1.001083) | 0.3035 fails (ρ ≥ 1.001543) |
| brute force (full history), K as certified | n ≤ 10: 0 violations, u_n = a_n, a_10 > c_10 | n ≤ 9: 0 violations, u_n = a_n, a_9 > c_9 | n ≤ 8: 0 violations, u_n = a_n = c_n |
| test_ctx (table vs real histories) | 0 / 0 up to Lmax 6, Pmax 8 | 0 / 0 up to Lmax 5, Pmax 7 | 0 / 0 up to Lmax 5, Pmax 7 |
| extra: small-K brute, random long walks, own table | 0 violations; table identical | same | same |

So the three certificates are reproduced by a second, independent program chain with independent per-node bounds: **SSM on Z⁴ for λ ≤ 0.556, Z⁵ for λ ≤ 0.3915, Z⁶ for λ ≤ 0.3025 [verified: two independent program chains (automaton, P_d, exact certificate), brute-force soundness to n ≤ 10 / 9 / 8 and table tests as above]**, resting on [HC] §§2–5 and notes Lemmas 0, A, B, T, Cor. C (refereed for general d in `notes/referee-13-zd-recency.md`: holds). Not "proved" in the lab's sense beyond that: AI referees only, no human.

Process notes: never more than 2 of my threads at once (1-thread `test_ctx`, brute-force and random-walk jobs ran in pairs or beside a 1-thread automaton build or brute force; the 2-thread growth/certificate/control runs ran alone). The Z⁴ run started at 14:23:55 after `/tmp/fam/jobs4.txt.done` appeared. Total wall time ≈ 13:48–14:57 UTC.

## Z⁵: λ = 783/2000, q = 19/10, K = 14, ranks `9 0 1 7 8 2 3 4 5 6  9 0 1 7 8 2 6 3 4 5 0`

| item | mine | lead | verdict |
|---|---|---|---|
| states incl. root | 3,964,560 | 3,964,560 | agree |
| distinct (state, target) pairs | 27,382,155 (30,154,608 with multiplicity) | 27,382,155 | agree |
| degree histogram (non-root; root deg 10) | 3:1641 4:22490 5:130579 6:426784 7:1015822 8:1569825 9:797418 | same, plus root 10:1 | agree |
| growth, exact Collatz–Wielandt (this rank string, K = 14) | ≤ 8.399355884364 | (lead gives 8.39957 for the start string, 8.43730 at K = 12 for this string) | — |
| a_n, n ≤ 12 | 10 90 810 7130 61930 530250 4510810 38110490 321184730 2700409690 22695764570 190597989930 | — | — |
| my P_1 … P_9 (·2⁻⁴⁰ ≥ α(d)) | 102653095760 118632207805 124644748744 127528527595 129075774910 129949613124 130447068972 130718826479 130848361065 | P file not opened | own |
| exact certificate P_deg(M′x)_s ≤ (2⁴⁰ − 2²⁰)x_s | **PASS** on all 3,964,559 non-root states, max ratio 0.998948183 (40 s, 2 threads) | PASS, float ρ 0.998967731 | agree (my ratio 2·10⁻⁵ lower: the lead inflates P by 1.00002) |
| control λ = 0.3925 | float ρ 1.001083028; exact-integer CW **lower** bound ≥ 1.001083028: no certificate exists | FAIL, float ρ 1.001103 | agree |
| brute force, full history, n ≤ 9 (K = 14) | u_n = a_n for n ≤ 9; c_n = a_n for n ≤ 8; c_9 = 321,059,450 < a_9 = 321,184,730; **0 soundness violations** on 364,280,970 (free walk, free child) pairs (89 s) | spec said "a_n = c_n" | sound [verified, n ≤ 9]; a_n > c_n at n = 9 is expected for this rule class (notes §5: only a_n ≥ c_n), see the remark below |

## Z⁶: λ = 121/400, q = 48/25, K = 14, ranks `19 0 10 9 1 2 8 3 4 5 6 7  19 0 10 8 9 1 7 2 3 4 5 6 0`

| item | mine | lead | verdict |
|---|---|---|---|
| states incl. root | 4,360,800 | 4,360,800 | agree |
| distinct (state, target) pairs | 33,137,172 (42,028,514 with multiplicity) | 33,137,172 | agree |
| degree histogram (non-root; root deg 12) | 5:1025 6:18692 7:120438 8:421404 9:1151655 10:1791403 11:856182 | same, plus root 12:1 | agree |
| growth, exact CW (K = 14) | ≤ 10.444110309757 | (K = 12: 10.4873) | — |
| a_n, n ≤ 12 | 12 132 1452 15732 168732 1791852 18909492 198499812 2078317572 21724544772 226979440692 2370698424012 | — | — |
| my P_1 … P_11 | 80873560704 93942082365 99026329443 101564681926 102997778092 103864145449 104407738198 104753657806 104972011301 105104668363 105178064852 | not opened | own |
| exact certificate | **PASS** on all 4,360,799 non-root states, max ratio 0.998677471 (49 s) | PASS, float ρ 0.998697162 | agree (2·10⁻⁵ lower, as above) |
| control λ = 0.3035 | float ρ 1.001542682; exact CW lower bound ≥ 1.001542682 | FAIL, float ρ 1.001562 | agree |
| brute force, full history, n ≤ 8 (K = 14) | u_n = a_n = c_n for n ≤ 8; **0 soundness violations** on 219,387,216 pairs (48 s) | a_n = c_n | agree [verified, n ≤ 8] |

## Z⁴: λ = 139/250, q = 93/50, K = 16, ranks `9 0 1 6 2 3 4 5  9 0 1 5 6 2 3 4 0`
Started 14:23:55 UTC, after `/tmp/fam/jobs4.txt.done` appeared (it was there at 14:23; not at 14:12).

| item | mine | lead | verdict |
|---|---|---|---|
| states incl. root | 57,807,058 (build 3 min 56 s, 1 thread) | 57,807,058 | agree |
| distinct (state, target) pairs | 320,132,342 (324,137,348 with multiplicity) | 320,132,342 | agree |
| degree histogram (non-root; root deg 8) | 0:752 1:28963 2:329403 3:1887371 4:6327767 5:14820487 6:22512243 7:11900071 | same, plus root 8:1 | agree |
| growth, exact CW (K = 16) | ≤ 6.341343134311 (8 min 48 s) | (K = 14: 6.3594; K = 12: 6.3900) | — |
| a_n, n ≤ 12 | 8 56 392 2648 17576 114248 738392 4729208 30237944 192517112 1224979352 7776551576 | — | — |
| my P_1 … P_7 | 141252081497 161373188870 168361670216 171371709838 172745284344 173328267578 173490482005 | lead's Pz4-556 (opened after): 141252095943 161376299954 168364990126 171375079331 172748622982 173331634976 173493853016, all ≥ mine | own |
| exact certificate | **PASS** on all 57,807,057 non-root states (752 of degree 0), max ratio 0.999787163; x from 11,532 to 2⁶⁰ (9 min 44 s, 2 threads) | PASS, float ρ 0.999806585 | agree (2·10⁻⁵ lower, as for Z⁵, Z⁶) |
| control λ = 0.5565 | float ρ 1.000491417; exact-integer CW lower bound ≥ 1.000491417: no certificate exists (9 min 4 s) | "pending" in the lead's summary | fails, as it should (margin 4.9·10⁻⁴, smaller than for Z⁵/Z⁶) |
| brute force, full history, n ≤ 10 (K = 16) | u_n = a_n for n ≤ 10; c_n = a_n for n ≤ 9; c_10 = 192,505,016 < a_10 = 192,517,112; **0 soundness violations** on 228,345,488 free pairs (63 s) | — | sound [verified, n ≤ 10]; a_10 > c_10 as for Z⁵ (trimming) |

## Certain-kill table and soundness, beyond the K = 14/16 brute force (all three rank strings)

| test | Z⁴ | Z⁵ | Z⁶ |
|---|---|---|---|
| `test_ctx` (checker's table vs real histories prefix·σ, whole string self-avoiding): stored length ≤ Lmax, prefix ≤ Pmax | Lmax 5 / Pmax 7: 113,128,630 histories, 1047 certain pairs (21 s); **Lmax 6 / Pmax 8: 3,894,395,342 histories, 7314 certain pairs (14 min 43 s)** | Lmax 4 / Pmax 6: 17,128,507 (3 s); **Lmax 5 / Pmax 7: 678,944,520 histories, 1299 certain pairs (2 min 41 s)** | **Lmax 4 / Pmax 7: 622,756,228 histories (2 min 10 s); Lmax 5 / Pmax 6: 256,555,121 histories, 1321 certain pairs (1 min)** |
| soundness failures / exactness gaps | 0 / 0 | 0 / 0 | 0 / 0 |
| brute force with full history at small memory (trimming drops contexts early), K = 4, 6, 8 | n ≤ 10: 0 violations on 228,345,488 free pairs at each K; e.g. K = 4: u_10 = 288,903,752 vs c_10 = 192,505,016 | n ≤ 9: 0 violations on 364,280,970 pairs at each K | n ≤ 8: 0 violations on 219,387,216 pairs at each K |
| random long free walks (referee 13's own free-walk test, own recency code; `logs/referee13-randwalk.c`): 20,000 walks of length ≤ 500, every free child checked against the checker's step function | K = 16 and K = 6: 0 violations, 61,943,969 free children each | K = 14 and K = 6: 0 violations, 83,088,823 each | K = 14 and K = 6: 0 violations, 103,624,527 each |
| referee 13's own certain-kill table (Python, explicit concrete histories; `logs/referee13-ck_own.py`) vs the checker's table | 182 entries, 0 differences | 358, 0 | 618, 0 |

Teeth: with the earlier checker's test rule (U ranked high, `9 7 1 3 5 2 4 8 9 5 7 1 3 2 4 8 6`) and its unsound mutant MUTANT2 (extensions ignored), the random-walk test finds 13,534 violations on Z⁴ at K = 8; `test_ctx` found 46 for that mutant earlier. For the lead's three rank strings, however, the table is *identical* with MUTANT2 (extensions ignored) and with MUTANT1 (j = 1 turn contexts dropped), so the mutants are not detectable there: for these rank strings the d ≥ 4 extension enumeration is correct but not load-bearing (see referee report §2.7).

Remark on a_n versus c_n. Notes §5: for the recency rule only a_n ≥ c_n holds (a kill whose context lies before the stored suffix, or before the walk's start, which the automaton cannot tell apart from "not stored", is applied only if certain). Z⁵ shows the first strict inequality at n = 9 at K = 14, Z⁴ at n = 10 at K = 16. Diagnosis: at K = 18, where no vertex of a walk of length ≤ 9 is ever trimmed, the same brute force gives u_n = c_n for all n ≤ 9 (`logs/C-brute-z5-K18-notrim.log`, 0 violations), so the excess at K = 14 comes from contexts dropped by trimming, not from the automaton's ignorance of the walk's start. Z⁶ (n ≤ 8) does not reach it. The spec line "brute-force a_n = c_n" in `results/zd-recency-2026-12-07.md` should read "u_n = a_n, a_n ≥ c_n, 0 soundness violations".

## Lead's P files (opened after my Z⁵ and Z⁶ numbers were in)
`results/zd-recency-2026-12-07-logs/Pz5-3915.txt`, `Pz6-3025.txt`: every lead P_d is ≥ my rigorous P_d (Z⁵: ratios 1 + 1.1·10⁻⁷ for d = 1, ≈ 1 + 1.9·10⁻⁵ for d ≥ 2; Z⁶ the same pattern). So the lead's P_d are valid upper bounds for α by my Arb bounds, and my certificates (with my own, slightly smaller P_d) do not depend on the lead's P files at all.
