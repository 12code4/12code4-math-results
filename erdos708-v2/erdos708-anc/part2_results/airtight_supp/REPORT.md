# Supplement audit (Appendices B–I), fresh checker

Release a4f0a995. Work dir work_supp/.

## Appendix B (general method)
- B.1–B.3 (Lemmas B.1, B.2, B.3): hold [proved, re-derived].
- B.4, B.5 (gcd mass, WZ): hold; ordered vs unordered pair bookkeeping checked.
- B.6 (Lemma C), B.7 (S1), B.8 (Ch): hold. a* = M sqrt(tau)/(2n-1).
- B.9, B.10, B.12, B.13, (B.4): hold, incl. reduced moduli equal to 1 (count 0) — not mentioned but harmless.
- B.14, B.15, (B.6): hold.
- B.16: GAP (wording): "As a function of r the left side is convex (b>=0)". f(r)=(U/2)sqrt r + b/sqrt r is NOT convex in r in general (f''<0 for r>6b/U). It is convex in s=sqrt r, which gives the same endpoint conclusion. Fix: "convex in sqrt r".
- B.17: holds; phi'' formula re-derived with sympy (code/symB18.py).
- B.18: holds; Phi_t coefficients, expansion xi+xi^2 g_t, dg_t/dy and step-8 derivatives re-derived with sympy (code/symB18.py).
- B.19: holds (steps 1–5 re-derived; the (iii)(alpha)/(beta) transfer is sound).
- B.7/B.8 thresholds (S1: 16,17,18,22,26,31; Ch: 93,107,116,148,192,255,271) reproduced exactly (code/s1ch.py; real M=cn^2 and ceil(cn^2) agree). Lemma 11.6 hypotheses hold from 92,106,115,147,191,254 (c=0.7..1/2).

## Appendix C
- Prop C.1 (X'), Prop C.2 (X6): proofs re-derived, hold. Remark C.3 correct.
- Table C.1 (X6): all 14 thresholds c=0.99..0.49 reproduced (mpmath 50 digits, own code/x6.py; fail at n0-1 at all 291 T; pass on next 60 n). [verified, float-50digit, not interval]
- Prop C.4 (X6C): proof holds (incl. the positive-part monotonicity, which is piecewise; fine). Thresholds 89 (13/20), 98 (31/50), 104 (3/5), 122 (0.55), 146 (1/2) reproduced and every n from n0 to 700 passes (code/x6c.py, mpmath 40 digits, exact quartic critical points for G). Covers joins with X6 (340, 409, 500, 623).
- RECORDS: the X6C sweeps ([60,446], [146,622], [122,526]) and X6/XV6/XV7 threshold runs cite lab entries only; there is no run record in anc/part2_results for any of them (only sources in part2_src/lower060, half/x6c_everyB.py).

## Appendix D
- Setting: holds. Prop D.1 (XV6): Case 1/2 re-derived, holds. Lemma D.2, Prop D.3 (XV7): hold; (H2) derivation via (Zc) correct (needs k>tau, true as k>y_m>tau).
- Table D.1 XV6 thresholds: 479, 617, 712, 759, 931, 1173, 1506 at c = 0.77, 0.7, 2/3, 0.65, 0.6, 0.55, 1/2 all reproduced (code/xv.py). XV7: see the XV7 sweep section.

## Appendix E
- Setting, Prop E.1, E.2, E.3: proofs re-derived, hold.
- Table E.2: D1L 58/64/68/81/97/119 and D2cL 80/89/94/112/134/165 at c=0.7,2/3,0.65,0.6,0.55,1/2 reproduced (own float implementation of B.18+B.19, code/dl.py; fail at n0-1 over all 2709 grid points).
- SHOULD-FIX (unused claim): Prop E.3 last paragraph says the D1L proof "applies to every type with m'=1 and k<=n+1 (D1L)". False as stated: for m'=1 with |V|>=2 one has v<=(2n-1)/2 so y_v ~ cn < sqrt(M0) and (H1) y_v>=y_m=sqrt(M0) fails; and Hall needs Lemma B.8 (Ch), not B.7. Only the D2cL half is used (Table 1, Regime IV m'=1). Fix: delete "(D1L), resp." and keep the D2cL statement.

## Appendix F
- Lemma F.1: (I2),(I4) fine; (I3) relies on Cor G.12 (checked in G).
- Lemma F.2, F.3, F.4: hold; Table F.1 constants (E,U,b,c_q,c_V,kappa, 4c_q/(2q-1)) all re-derived by hand.
- Lemma F.5 (C1Q): holds; Phi expansion for general q, xi+xi^2 g_t identity, dg_t/dy re-derived with sympy (code/symF.py); step-8 derivative re-derived by hand.
- Cor F.6, Lemma F.7 (C2J), Remarks F.8, F.9, Prop F.10: hold. Remark F.11(e) numerics (28/24, 216/208) reproduced.

## Appendix G (rows at c >= 0.6 and Regime III)
- G.1–G.31 hold [verified by reading]: G.10–G.13 constants, Lemma J (G.14), G.15 derivative,
  D2n5J tail algebra, G.18–G.21 (L2, the D count, Lemma CB, LOC), K3 case analysis, K4 window (−15),
  TRI, the case tree, G.29–G.31. (HS4E): the condition d0 = 2 < λ_x holds automatically for x ∈ G*.
- Same wording gap as B.16 in G.5.2 (C2h) and in Lemma I.4: "the left side is a convex function of r
  (b >= 0)". (U/2)√r + b/√r is convex in √r, not in r. The max-at-endpoints conclusion is right. Fix: "convex in s = √r".
- **Tail gaps at c = 0.55 (original Regime III route):**
  (a) D2nL "above 3000 the D2n5J tail applies" (rowsG2.tex l.588). The tail at N1 = 3000 is certified only
      at c ∈ {0.99,…,0.77} and at 0.65 and 0.6 (l.545, l.563). It is not certified at 0.55, and H.9 does not
      give one. So the D2nL row at 0.55 (start 269) has no stated coverage for n > 3000.
  (b) LOC at 0.55 starts at 122 (H.9), and the LOC tail table goes down only to c = 0.6.
  Under the proposed fix (Theorem H.22 on [0.55,0.6) for n >= 597), (b) is replaced by LOC3 at 1/2, which
  has a proved tail (see H below). (a) is replaced by D2P → Theorem 10's D2n, which is cited, not proved (see I).

## Appendix H (D4P, VVs/VVu, HS3G/HS4G3, LOC3, K5''', Theorem H.22, the strip)
- H.1–H.18 hold [verified by reading]: VVs (H.5), the D4P piece logic, (P5)/H.8, VVu (H.12), the H.13 error term,
  H.15, HS-G (H.16), H.17, H.18.
- (H1)/(H2) closed forms [proved, checked by hand]. 4n(2n−1)^4 < 64n^5 <= c^3 n^6, so n >= 64/c^3. And
  36n(2n−1)^4 <= 576 n^5 <= c^3 n^6, so n >= 576/c^3 (4608 at c = 1/2). Their finite range [60,4607] has no
  record in part2_results.
- Prop H.20 (LOC3 tail) holds [verified by reading]. Region-1 bound: t = ⌈M/X⌉−1 >= M/(n+H−1)−1 >= t0(n),
  and g(K') is concave in K'. **Recomputed in exact rationals (code/loc3tail.py):** (B1,B2,H,max Db) =
  (12,6,193,4849). Every condition (T1),(T2),(R2b),(R1a),(R1b) holds at N = 5277. At 5276 only (R2b) fails,
  so 5277 is least. (T2) also holds with q = ⌊K²/4⌋.
- H.21 / I.16 (K5''') holds [verified by reading]. Exact scan: 109⌈n²/2⌉ >= 25(2n−1)(n+33) fails last at
  n = 360, so the start is 361 ✓. At ⌈0.55n²⌉ it fails last at 162.
- Lemma H.23, Prop H.25, Prop H.26 hold [verified by reading]. In H.26, the options are independent per type
  because LOC/D3lem give facts true of all violators. That is correct.
- Lemma H.24 (OV) holds [verified by reading]. The charging argument needs gcd(v,w) | w, w ∤ v ⇒ gcd <= w/2. ✓
- **Theorem H.22 is conditional on the cited row D2n** (rowsG3.tex l.662: "and the row D2n cited in the box of
  Section r22:appl"). D2P at c = 1/2 is checked by checker A on every n of [218, 2,483,346] (l.329). Above
  that, the m = 2 antichain type (and m' = 2) rests on Theorem 10's D2n [Entry 236], which is not proved in
  the paper. See the D2k3 fix in section I.
- H.10 (strip): GS-feasibility in work050 is defined by "M ∈ GS(M;2n−2)", and Corollary H.27 uses M ∈ A.
  Both are in the strip only (n <= 596, [1/2,0.55)), not in Theorem H.22. The text at l.953–959 states this honestly.

## Appendix I (Prop D′ family, Lemma BB)
(Prop D′ / Lemma C1 / Table r22:tab are the other checker's. I read them for M∈A and recomputed Table I.1.)
- I.1, I.2 hold [verified by reading]. Inclusion–exclusion ranges: (−(2^{q−1}−1), 2^{q−1}) and
  spare >= δ(s−1) − (2^q−1).
- I.3 holds as stated. I.4 has the same convexity wording issue as B.16.
- **Table I.1 reproduced with my own mpmath(50-digit) evaluator (code/dprime.py)**, written from the text.
  Each threshold passes at n0 at the listed (T,λ) and fails at n0−1 on the whole grid:
  - D3: 0.7 → 188,716; 0.6 → 501,650
  - D3k3 at 1/2 → 1,391,829
  - D4 at 0.55 → 33,043,156
  - D4k3 at 1/2 → 63,735,044
  - [verified, float-interval-free mpmath, not certified]
- **NEW: D2k3 (q=2, ex=3)**
  - At c = 0.55, b* = 1.1e6/(1999·1003) = 0.5486 >= 1/2, so Prop I.5 applies as stated.
    My evaluator: pass from n0 = 26,071 at (T,λ) = (2.47, 0). It fails at 26,070 on the grid and passes at
    2n0, 10n0, 1000n0 and 10^12 [verified, mpmath 50 digits, not certified].
  - 26,071 << 2,483,346, the end of D2P's checked range. So on M >= 0.55n² the m = 2 antichain and
    m' = 2 types are covered for every n >= 218 without the cited D2n:
    - D2P∧HS3G on [218, 2,483,346]
    - D2k3 at 0.55 with Hall from H.18, k <= n+3 from the E2 count (m = 2) or LOC3 (m >= 3), for n >= 26,071.
  - At c = 1/2, Remark I.9 is right that b* < 1/2 for every N*. But the only use of b* >= 1/2 is
    "b*k >= τ/2" in replacement (i) (and again in (iii)). For q >= 2, Prop dtwov gives
    k−1 >= |S(v1)∪S(v2)∩I| > 2M/(2n−1)−3, so b*k > b*(2yo−2), and b*(2yo−2) >= M/(4n) holds easily
    (at n = 1000, M = n²/2: 248.5 >= 125; it increases in M and n). With (C1)'s "b* >= 1/2" replaced by this,
    my evaluator passes D2k3 at c = 1/2 from n0 = 39,361 at (2.49, 0) [sketch for the patch; verified (mpmath) for the number].
    That would remove the D2n citation from Theorem H.22 entirely.
- Lemmas I.12, I.14, I.15, I.16 hold [verified by reading].
  - Bound term: xi·fi >= f(Ki)·Π_{j≠ji} cj · max(c_{ji} xi, x_{ji}). It is monotone in x, and x^min <= x^W.
  - Constants: Σ_{i<K}(2^{K−i}−1) = 2^K−K−1, giving 31 for K = 5 and 15 for K = 4.
- 109/25 witness recomputed exactly: F(18,24,27,28,30) = 275/63. An exhaustive search over 5-antichains
  with max <= 46 (code/k5.py) gives min F = 275/63 at that set [verified, exact fractions].
  The B&B itself is not rerun by me. Record: part2_results/s22/bb22_K5_109_25_B18.txt exists.

## M∈A usage (coordinator item): rows used by Theorem H.22 at c = 1/2
Method: read each row's proof and every sublemma it cites, and grep all rows*.tex for "M\in A",
"\max A", "GS(M" (as a membership of M). Every row takes A ⊆ GS(M;2n−2), |A| <= n, a <= M for a ∈ A,
and (n,M). GS appears only as an element property (a ∈ GS ⇒ λ_a² > τ; GS ⊆ G*; a small value v ∉ GS).
"An element with both pieces in P is their product vw <= M" uses a <= M, not M ∈ A.
| row | where | M∈A used? |
|---|---|---|
| X6 / X6C at 1/2 | C.2, C.4, H.7 (k <= n via product >= 4n² > M) | not used [verified by reading] |
| XV6, XV7 | D | not used [verified by reading] |
| D1, D2c (and D1L, D2cL) | E | not used [verified by reading] |
| D_qL template, C1Q, C2J | F | not used [verified by reading] |
| D2n5J (+tail), D2nL, D3Y, LOC, HSL, K4/K5, Ch | G | not used [verified by reading] |
| DqP, D4P, D4P-VVu, VVs, VVu, OV, D4P-VVu-S | H.1–H.15, H.24–H.25 | not used [verified by reading] |
| HS3G, HS4G3 | H.16–H.18 | not used [verified by reading] (uses M >= 4n−2, 6(2n−1) <= M0, (H1)/(H2)) |
| LOC3 and tail | H.20, G.18–G.20 | not used [verified by reading] |
| K5''' | H.21, I.12–I.16 | not used [verified by reading] (U_W ⊆ U_V ⊆ N(P)) |
| D3k3, D4k3, D2k3 (Prop D′) | I.1–I.8 | not used [verified by reading] |
| Theorem H.22 statement/proof | rowsG3 l.661–700 | not used: hypothesis is A ⊆ GS(M;2n−2) |
| **D2n (Theorem 10, Entry 236)** | not in the paper | **cannot be checked: cited only** |
| main-paper Lemmas 9.2 (dGS), 10.1 (dT), 11.1, 11.2, B.14 | main paper | other checker's scope; Theorem H.22 assumes them |

The only uses of M ∈ A in B–I are in the strip: work050's feasibility "M ∈ GS(M;2n−2)" (H.10.2) and
H.10.6 / Corollary H.27 (n = 15, M ∈ {114, 117}). Neither feeds Theorem H.22.
Caveat: what I checked is the written proofs. Checker programs (A/B) that implement the rows were not read for M∈A.

## Join table under the proposed fix (Theorem H.22 on [0.55n², 0.6n²) for n >= 597; every row at c = 1/2 covers all M >= n²/2)
| type | low range (checked) | hand-over | status |
|---|---|---|---|
| V=∅ | X6C [146,622] (B; A [60,700]; my x6c every n to 700) | X6 >= 623 (my x6 repro) | joined |
| V={v}, v²>M | XV7 [231,1505] (my sweep: every n in [231,1506] passes, last fail 230) | XV6 >= 1506 (my n0 = 1506) | joined; no record for XV7 |
| V={v}, v²<=M | D1L 119.. (record B [597,16115]) | D1 >= 10,334 | joined (my sample every 97th n: pass) |
| v|w, m'=1 | D2cL/Ch 255.. (record B [597,16115]) | D2c >= 16,115 | joined (my sample: pass) |
| antichain pair, m'=2 | D2P∧HS3G [218, 2,483,346] (A every n; B 94 samples) | D2n (cited) | **gap; closable by D2k3 at 0.55 (n0 = 26,071, mine)** |
| m>=3 | LOC3 [163,1500] per n, [1501,5277] blocks (record second_checks/loc3) | tail N = 5277 (mine: exact, least) | joined |
| m'=3 | D3P∧HS3G [333, 1,391,829] | D3k3 >= 1,391,829 (mine) | joined; no record for D3P sweep |
| m'=4 | D4P-VVu∧HS4G3 597..; D4P [849, 63,735,044] A every n (B 94 samples) | D4k3 >= 63,735,044 (mine; record thm14/ref17) | joined; no record for D4P/D4P-VVu sweeps |
| m'>=5 | K5''' >= 361 (closed form, mine) | — | joined |
| Hall | HS3G >= 196, HS4G3 >= 360 | closed forms 4608 | joined; no record for [60,4607] |

## XV7 per-n sweeps (own code, code/xv7.out)
For every n from n0 to the XV6 start, mine passes and the last failure is n0−1, with n0 = 231, 187, 154, 129, 123, 109
at c = 1/2, 11/20, 3/5, 13/20, 2/3, 7/10. This matches Table D.1 exactly, and the ranges join XV6 (1506, 1173, 931,
759, 712, 617) [verified, mpmath; T grid 1.10..4.00 step 0.01, λ ∈ {j/4}]. No XV7 record exists in part2_results.
