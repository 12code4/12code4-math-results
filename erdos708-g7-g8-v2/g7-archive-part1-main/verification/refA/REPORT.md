# Referee report refA (base layer and large-M route), 2026-11-28

Saved by the coordinating thread from the refA agent's hand-back (the agent could not write report files itself).
Claude checking Claude: code written from the lab's written statements only; no lab src/ code run or reused.

## Verdict
No GAP and no FALSE in scope.

HOLDS: (D), (K), Lemma 2 (per-prime Hall); W, W′; general Peeling (T ∋ max S allowed); PM; GS and GS(M;r) = ∅ for M ≥ r²(r+2);
Lemma A(a); ZR/ZK; Lemma S1 / Theorem S (★) (wording only: the R_p = 1 loop case needs the split "u ∉ T, or every p²-element in T",
handled but reads as automatic); Theorem S §4.4 class max for n = 7 and Corollary K₄; Lemmas BL, PC, IN, NK, RG, AB;
Theorem OE (with the Entry 145 fixes; IN(b) can replace the "exceptional ⇒ Λ-step" bullets; AB(d) does not need b ≠ M);
Theorem C; Lemma NF (uses only h ≥ 10, so the Entry 210 fix is needed and correct; NF1 follows from NF2); NF-G; SM; Corollary ST (a)(b);
D7 (i)(ii); Lemma 7S (binding constant 30625 = 175² from t = 25 only); exhaustiveness of the reduction (Γ₂ or some β ≤ 1, no third case).
Corollary ST-low: logic holds; the count 146 not recounted here (refereed in Entry 203).

## Computations [verified], own code in src/, results in results/
- GS(M;7), 125 ≤ M ≤ 440: union {125,147,175,245,343}; |G| = 2 on [147,167] and on [175,199]; never two multiples of 7; ∅ on [441,700].
- MS per-M search (ms_search.c, independent C): [448,3499] 5013 survivors at 131 M, identical sets; [3500,4731] 21 survivors
  (3565: 6, 3625: 9, 3683: 6), identical; [4732,30624] 0 survivors (7 seeded M, 25 145 cliques, all killed by NF2′); [30625,60000] 0.
- Base layer by brute force (peel_brute.py): 20 000 random sets, (K) 65 494 / Peeling 284 028 (152 014 with T ∋ max S) / ZK 70 395 checks,
  0 violations; bound tight in 33 659 cases (negative control).
- §4.4 class max n = 7 (classmax7.py): max 9, attained by K₄ + loop.
- [heuristic] Adversarial window search on the 21 [3500,4731] survivors: max h = 7; positive control finds h = 9 for G1.

## Not checked by refA
Theorem ZV and Lemma TY; the ZV DP runs on MS survivors; Theorem G2′; Theorem DL; the σ₁ = 8 extension; Part A; part-B below 448;
the count 146; the inputs g(3)..g(6).

Compute: about 0.3 core-hours, nice 19, this cloud container.
