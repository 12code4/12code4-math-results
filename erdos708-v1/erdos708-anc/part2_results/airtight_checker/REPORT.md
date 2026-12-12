# Independent checker report (erdos708v2, release a4f0a995) -- work in progress

## Job A: removing the cited-only step (row D2n at c=1/2)

### A1. Reordered gcd part of Lemma r22:lem:C1 [proved, by hand, line by line]
g(a,t,b) = a^2 - a t - b^2 + b t on the point (a,t,b) = (W/L*, tau/L*, y_V/L*), x = k/L* in (0,1/T].
- (ii) first: t -> t_lo = t* x. t_lo <= t by (r22:eq:frozen) (t* k <= t* k_max <= tau).
  dg/dt = b - a, independent of t, and <= 0 since a >= b (W = Y + y_V >= y_V). So g does not decrease on the whole segment. OK.
- (i) second, with t = t_lo: b -> b_lo = b* x. b_lo <= b by (frozen) (b* k <= b* k_max <= y_V).
  dg/db = t_lo - 2b. On the segment [b_lo, b], b >= b_lo = b* x >= t* x/2 = t_lo/2 iff b* >= t*/2, which holds since
  b*/t* = 2qN*/(2N*-1) > 1. So dg/db <= 0 on the whole segment and g does not decrease. Only b* >= t*/2 is used. OK.
- (iii): a -> A0 + A1 x (upper bound: a < A0 + q/L* = A0 + (q/k) x <= A0 + A1 x, since k > k_min).
  dg/da = 2a - t_lo; on the segment a' in [a, A0+A1x], a' >= a >= b >= b_lo >= t_lo (b* >= t*), so 2a' - t_lo > 0. OK.
- Final: g(A0+A1x, t*x, b*x) = P - A0 t* x - A1 t* x^2 - b*(b*-t*) x^2 <= P - N, uses A0 = 1+eta >= 1 (eta > 0) and A1 t* >= 0.
  N >= 0 uses b* >= t* (automatic). g(original) >= 0 since Y >= 0 and Y + 2y_V - tau > 0 (y_V >= q y_o > tau).
  (k/2n) g <= lambda_n g <= lambda_n (P - N) <= lambda_n P - N/2 uses g >= 0, k <= k_max, N >= 0, lambda_n >= 1/2. OK.
- Nothing else in r22 uses b* >= 1/2: Lemma C2 (no b*), Lemma mono ("t*, b* do not depend on (n,M)"), Corollary (cites the two),
  Prop Dprime (cites the two). The only occurrences of "1/2" bound on b* are: the definition of (C1) (line 61), step (i) (line 196),
  step (iii) "b_lo >= t/2" (line 201), Remark r22:rem:q2 (lines 367-373), the box (409-411), and the abstract of the supplement.

### A2. Row D_2^3 at c = 1/2 [verified, two own evaluators]
Evaluators written from the text only: rowD.py (mpmath iv, 60 digits; log/exp for roots) and fracD.py (exact rationals,
endpoints rounded outward to 1e-50, integer k-th roots at scale 1e40). (C1) here = sup_{0<x<=1/T} f < 1 (no b* test);
a2 > 0 so sup = max(a0, f(1/T)) (vertex branch implemented anyway).
- Reproduction of Table r22:tab: all 8 rows reproduced EXACTLY by rowD.py on the stated grids (q=3: T in 2.00..5.00; q=4: 2.00..6.00;
  lambda in {0,1/4,1/2,3/4,1}): pass at the listed (T,lambda) at n0, and at n0 the listed point is the ONLY passing grid point;
  all points certified false at n0-1 (no undecided points). fracD.py also certifies the pass of D3k3 and D4k3 at their n0.
- D_2^3, c=1/2: b* = 1000000/2004997 = 0.49875 < 1/2 (so the released (C1) fails, as Remark r22:rem:q2 says), t* = 0.249252.
  At n0 = 39,361, (T,lambda) = (249/100, 0): (C1) T, (C2) T in both evaluators. f(1/T) <= 0.998373; (C2) lhs/rhs <= 0.9999923
  (C2 is the binding condition; margin 7.7e-6, far above the 1e-40 interval width).
  At n0 = 39,361 this is the only passing point of the grid T in {1.50..6.00} x lambda in {0,1/4,1/2,3/4,1} (2255 points).
  At 39,360 every one of the 2255 points is certified false (both evaluators; 0 undecided).
  Spot passes (rowD.py) at (2.49,0): n = 39362, 39368, 78722, 393610, 39361000, 1e9, 1e12 (consistent with Lemma r22:mono).
- Lemma r22:mono re-read for q=2, e_x=3: no step uses b* >= 1/2 or q >= 3. [proved, by hand]
- Remark r22:rem:q2's claim b* < 1/2 for every N*: N^2/((2N-1)(N+3)) < 1/2 iff 0 < 5N - 3. True. [proved]

### A3. Coverage [proved modulo the cited lemmas of the paper]
Type of D2P at c=1/2 (Section r3:half): (a) m = 2, V = {v,w} antichain: V_min = V, |V_min| = 2, D_A(V) <= 3 (only v^2, vw, w^2),
k <= n+3; (b) m >= 3, m' = 2: LOC_3 (n >= 163) gives k <= n+3, D_A(V) <= 3. In both, Hall for the small values alone from
Lemma r3:HS3G(1) (m' = 2, D_A(V) <= 3, (H1), n >= 196 at c = 1/2). This is exactly (r22:eq:type) with q = 2, k_max = n+3,
and Remark r22:rem:inputs allows the non-minimal values of (b). Prop r22:Dprime needs n >= N* = 1000 and cn^2 <= M < n^2: fine.
So: D2P on [218, 2,483,346] (as reported by the paper's checkers; not rechecked here) and D_2^3 on [39,361, oo) overlap on
[39,361, 2,483,346]; every n >= 218 is covered, and the start of the type in Table r3:tab:half (218) is unchanged.
For (a): k <= n + D, and D <= 3 because by Lemma dT(2),(4) an element with a big piece has only one hard piece, so an
element with both hard pieces in P has two small pieces v,w in V with product the element (v^2, vw, w^2). OK.

### A4. Verdict on the fix: HOLDS WITH CHANGES (the mathematics holds; the text must be changed consistently)
Required edits: (C1) drop "b* >= 1/2" (rowsS22 l.61); rewrite the gcd part with (ii) before (i) and the justification
"b_lo >= t_lo/2 since b* >= t* >= t*/2" in (i) and "a >= b >= b_lo >= t_lo" in (iii); delete/replace Remark r22:rem:q2 and the box;
add the row D2k3 (q,e_x)=(2,3), c=1/2, n0=39,361, (249/100,0) to Table r22:tab with its own grid T in {1.50..6.00}
(the table text says 2.00..5.00/6.00 for q=3/4); add item (d) to Section r22:appl; and update every other mention:
supplement abstract (l.23-24), main abstract (erdos708v2.tex l.27-28), intro (l.99-100), AI-use section (l.695),
part2.tex l.318-320, rowsG3 l.332-333, 338, 662 (Theorem r3:thm:half hypothesis), 692. Also "What was computed":
h17.py / ref17.py test b* >= 1/2, so as coded they would reject this row; say which program certified it.
The analogous Case-1 proof in rowsG1 l.1042-1063 (rows D1, D2c) also assumes b* >= 1/2; it is not needed there either
with the same reordering, but there the checkers' b* >= 1/2 holds, so no change is required.

## Job B: main paper

### Part I (Sections 2-7) -- read line by line [proved by hand unless stated]
Lemma structure (a)-(d): holds. gamma_d remark: holds. Lemma count: holds. Prop hall: holds. w_v bound: holds.
Lemma mult, one, lcm, two: hold. Lemma three: all case bounds hold; threshold n >= 15 is exactly right (n = 14 gives 27 < 28).
Remark after Lemma three: [verified, exhaustive z <= 500, exact rationals, Y = z (T/n is increasing in Y)]: min T/n = 21/8 at (6,8,9).
Lemma many: holds. Prop cs: holds (both branches, strictness OK). Lemma C3: holds; every constant reproduced in sympy:
 K/expr identity (n h(theta) >= 1 squared equals K / (eta^2 lambda^2)), K(7/4,1/9) = 593/20412, K(3eta,eta) polynomial and 584/729,
 dK/deta < 0, 5sqrt3/12-1/2 = 0.2216878 (paper 0.22168, safe), 3/2 - sqrt3/4 = 1.066987, Case 2a positive at 32 not 31,
 81 h2(13/27) - 1 = 17.236, Case I value 1/28.
Prop computer (a): R0(n) table reproduced exactly for n = 15..80 (own code, exact rationals), max #M = 651. [verified]
Prop computer (b): Q_d failures: 1,630, the per-n counts, M ranges and d lists of the table reproduced exactly; Q'_d holds at all;
 least slack 19/12 at n=18, M=324, d=25 reproduced. [verified, exhaustive, exact rationals]

### Appendix A [proved by hand; finite parts verified]
Lemmas K, pack, peel, GSapp, TV and Theorem small: hold.
Characterisation of packable at (r,2) used by the scan: checked against the definition for n <= 6 (all M, all d). [verified]
Table row "M": 0,3,13,25,40,65,95,115,154,198,237,298,358 reproduced. [verified, exhaustive]
Row "max TV": reproduced for n = 3..7 by exhaustive enumeration of all n-subsets (4,6,9,10,12). n = 8..14 not rechecked.

### Part II summary (main paper)
Lemma dGS, dpeel, dT, Prop dSDR, Cor dreduce, (eq:dR1), Prop dX (both cases, constants 61/100, 300/283, 9/20, 11/20, 19/20),
Lemma dtau, dA, dB (i)-(iii), Prop dtwov, Lemma dc1 identity, dc5, Prop dR (read): hold.
Lemma dVV [verified, exhaustive: q=2 to 300, q=3 to 150, q=4 to 60]: max ratios 2/5, 20/31, 6/7, equality only at (2,3), (2,3,5), (4,6,10,15).
(15,114),(15,117): |GS(M;28)| = 47, 39, 39 (M = 114,117,120) and max TV over 15-subsets containing M = 25, 25, 26 reproduced by an own DP
(exact DP; GS built from the W-prime definition by brute force; at M = 114, 117 no composite piece fits, so GS = {Omega >= 3}); the stated witness has TV 25. [verified]

### MUST-FIX found in Job B
M1. Coverage of m'=3 (and the large-n tail of D2nL) in the band [0.55,0.6) is not documented. Section r3:sub055 gives only
 starts for D3Y (363/344/332/320/305) with no range and no tail; D3Y is a finite-range row (at c>=0.6 it is stated "on [n0,446]"
 and D3Lv takes over from 447). Nothing in the paper says what excludes m'=3 for large n at c in [0.55,0.6): Table r2:tab:thr has
 no 0.55 column for D3Lv, Section r22:appl(a) covers only c in [0.6,0.77), and Table r22:tab lists D3 at 0.55 (826,450) as
 "(recorded)", i.e. unused. The lab notes (band055 note, l.44; Journal Entries 255-266) say D3Y was swept on [n0,526] and
 "D3Lv at 0.55 (S36, 526) covers n >= 526". Fix: state D3Y's checked range at each c' ([n0,526]); add D3Lv at c=0.55
 (n0=526, grid point, checked range up to H=826,450 with checker A every n and B sample) to the D3Lv table; mark D3 at 0.55 in
 Table r22:tab as used ("D3Lv above H at 0.55") and extend r22:appl(a) to c=0.55 (HSL from 191, split from ?). If D3Lv at 0.55
 was never swept up to 826,450, this is a real gap in Theorem dense (0.55). Similarly D2nL at c'=0.55 "above 3000 the D2n5J
 tail applies", but the D2n5J tail is stated as certified only at c >= 0.6 (rowsG2 l.563); state the tail at 0.55 (or say what
 covers the antichain-pair and m'=2 types above 3000 in [0.55,0.6)).
 [The tail D3 at 0.55, n0 = 826,450 at (301/100,0), I verified: pass, unique pass on grid, n0-1 fails on the whole grid.]

### SHOULD-FIX
S1. Table dbands caption: "Smaller n are handled by the certificate" is false for [1/2,0.55), 496<=n<=596 (rows + Lemma OV, no
 certificate); the footnote says so; reword the caption.
S2. Citations not confirmable (fetch-limited or not found in the accessible versions): Hu's Lemma 2.2 constant 2+1/9 (Zenodo
 rate-limited); Chen's g(n)<=12n (Lean) / 11n and g(10)>=14, g(12)>=17 (only a Sept 8 stored copy of the README was
 reachable; it shows 81n, 33n in Lean and no such lower bounds); Paliy "n/M >= 3/8" (the Nov 26 README says n/M >= 0.3960;
 the current README adds 2n-2 for n/M >= 0.1473, M large, and g(n) < 2n for n <= 100). Re-check each against the cited version.
 Confirmed: Hu README (2n+3 at M>=n^2, 2n at M>=(n+3)^2, n>=10^6, high-demand prime part with M>=2n, M<=2.0001n);
 Paliy quadratic-exact.md (M>=n(n-1), 2n-1, absolute N, four sites, Lean file), subquadratic-exact.md ((199/200)n^2),
 quadratic-matching.md (floor sqrt M >= 4n/5+3, sufficiently large n), finite-cofactor-hall.md (2n-2 if M<=2400 or n<=100,
 every interval length); Paliy g(7)=9, g(8)=11 Nov 24, 12<=g(9)<=13 Nov 25 (supports the priority sentence);
 n^{10000/8201}=n^{1.21936} (paper's 1.2194 is a valid rounding); Chen 8n^3 => 2n, 9n^2 => 3n; erdosproblems 708 statement.
 Not reached (rate limit): Wang, AlphaChad5000, Zenodo records (Berg, Huang, Sch, Work, Hu g7), Tripodo, nil-commits, Keerthan.
S3. Hu26 bib says the Zenodo record is "also aiXiv preprint" - could not confirm.
Not verified: max TV for n=8..14; the {20,...,400} example; the certificate runs (Section 12) - none recomputed;
 Lemma dHSL; supplement proofs other than r22.

---------------------------------------------------------------------------------------------
# Follow-up (2026-12-06): M1 fix and citation retries

## 1(a) Theorem r3:thm:half for n >= 597 in place of the 0.55 rows' large-n ends

Verdict: the fix is sound in structure. It is legitimate for Theorem 1.4 only if the paper also states
(and sources) that no row used at c=1/2 uses M in A. As written, the paper says the opposite
("For the rows at c=1/2 this is not claimed here", part2.tex l.248; r3:scope "not claimed here").

- No circularity [verified by reading]. thm:half's rows (X6C, XV7, D1L, D2cL/Ch, D2P^HS3G, LOC3,
  D3P^HS3G, D4P-VVu^HS4G3, K5''') are evaluated at M0=ceil(n^2/2) and are monotone in M. Their large-n
  ends are X6 at 1/2 (from 623, monotone in n), XV6 (1506), D1/D2c (10,334/16,115; B every n
  [597,16115]), D3k3/D4k3 (Prop D'), D2k3 (Job A, replaces D2n) and the LOC3 tail (Prop r3:LOC3tail,
  N_t=5277). None of them refers to the band [0.55,0.6), to Theorem dband or to the certificate.
- Same setting [verified by reading]. thm:half: n>=597, n^2/2<=M<n^2, every A in GS(M;2n-2) with
  |A|<=n, every window of length M -> no least violator. This is the hypothesis Cor dreduce hands over.
- M in A. Q5 [proved, independent checker] covers D_qL (D1L, D2cL), D3Y, D4P (incl. DqP at c<=1/2,
  D4P-VVu), XV7 and D2n5J. Q2/Q4 [sketch, reading] cover X6C at 1/2, K5''', HS3G and HS4G3. The round-2
  referee covers the LOC3 tail and Prop D'. I read the proofs of Lemma r3:HS3G, Lemma r3:K5,
  Prop r3:LOC3tail and Remark r1:rem:X6C myself. None of them uses M in A or an element equal to M: they
  use only values <=2n-1, M, G*(M), k<=n+3 and window counts [verified by reading; the cited sublemmas
  were not re-read, and those are the ones already claimed at c>=0.55]. Remark r22:rem:inputs makes
  Prop D' (D2k3 included) a statement about any A in GS. So the claim can be made, with sources.
- Without that claim, the fix proves Theorem 1.4 only for gap-smooth sets with n>=597.

## 1(b) Rows of r3:sub055 on [start,596]
Main sources: Supplement (rowsG1 l.753-775, l.905-930, l.1155-1170; rowsG3 l.310-321, l.455-467),
anc d1l_d2cl_B, lab below23/run1, band055 note, journal Entries 254/266/276. All checks are
[verified] by the cited checkers only, unless marked "mine".
| row (start) | records | [start,596] |
|---|---|---|
| X6C (122) | A [60,526] (lab), A [60,700] (coordinator); B every n [122,526] (sampled, every n hit) and 112 log-uniform draws in [527,700]; X6 at 0.55 from 500 (pass/fail certified, monotone in n) | yes |
| XV7 (187) | A every n [20,2200]; B every n [187,517]; XV6 from 1173 | yes (B only to 517) |
| D1L (97) | A every n [30,25000]; B every n [474,16115] | yes; [97,473] A only |
| D2cL (134) / Ch (192) | A [30,25000]; B [474,16115]; Ch exact (mine: last failure 191, n<=1e5, then monotone) | yes |
| D2nL (269) | A every n [60,3000] (below23/run1/D2nL.txt); tail at N1=3000 also certified at 11/20 (d2n5j_tail.txt); no checker B record at 0.55 found | yes, A only |
| LOC (122) | cnt.py [20,4000]; locwide [4000,66331]; S27 tail | yes |
| K5 (197), HSL (191) | exact polynomials (below23/poly.txt); HSL reproduced (mine: last failure 190) | yes |
| HS4G (178/175/91/90/88) | exact A=B [16,640], HS4E closed form above (385/365/346/329/312) | yes |
| D3Y (363/344/332/320/305) | A every n [100,526] at each c', B every n [n0,526] (sampled, every n hit), failure at n0-1 certified by A and B; coordinator: A every n [100,700] at 11/20, B 174 uniform draws in [527,700] | yes ([527,596]: A, plus B draws) |
| K4 (-,-,1234,492,307) | exact | only needed at 0.59 (ties D4P) |
| D4P-VVu (474/463/446/413/307) | A every n [250,517] at each c'; B every n from start to 517; above 517, D4P at 0.55: pieces 1/200 A and B every n [518,633]; pieces 1/20 A [634,2145] + B 276 samples | yes |
Mine: no independent X6C or D3Y evaluator. Writing one is not quick, and X6 (closed form from 500)
already covers X6C on [527,596].
Single-checker spots: D2nL [269,596]; D1L/D2cL [N(c'),473] for c'=0.56..0.59. These sub-band starts
are below 474, so the sentence in rowsG1 l.1169 ("Below the band starts these rows are used only
through the work lists") is wrong for those sub-bands. XV7 [518,596].
Cheap fix: run checker B on D2nL at 11/20 for every n in [269,596], and on D1L/D2cL at 11/20 for
[97,473]/[134,473] (each takes seconds with d1l_d2cl_B/every_n.py).

## 2 Citations (retry 2026-12-06)
See the handback message for the table. Zenodo: rate-limited or robots-blocked again (Hu, Huang,
Schubr). Keerthan (iis journal) not found by search.
