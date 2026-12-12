# Referee report refB (ZV, type DP, Part A lemmas), 2026-11-28

Saved by the coordinating thread from the refB agent's hand-back (the agent could not write report files itself).
Claude checking Claude. Code written from the journal's statements; the lab's `canon`/`gamma2_types` read only to copy the canonical ordering.

## Verdict
No GAP and no FALSE in scope.
HOLDS: ZR / Corollary ZR7; ZK (wording: Remark (i) should say max(1, κ) = 1); Theorem ZI / ZI7 (with R38's fixes); ZI4 / staged filter;
ZT interior prune (relative to the enumerator's search space); ZV / PV / Theorem ZV; FL / TY (σ₁ = 8 needs only M ≥ 448);
Theorem G2′ at σ₁ = 26 and σ₁ = 8 (full re-run, identical type by type); type enumeration complete (1 220 154; all 8 list files sha256-identical);
the two K₄ exceptions (also close without OE or Theorem C: h(K₄) ≤ 7 by Corollary K₄, then peel p₀² with two prime pieces, or 2p₀p₁ with
the piece 2·min(p₀,p₁) ≤ M/8 and one prime); Lemma R (cap model exact); Lemma RF (with R33's corrected argument).
Flag F3 on Γ₂: not needed. Γ₂ closes at σ₁ = 8 with no g(n) base bound at all.

## Computations [verified], own code in src/, results in results/
- types_enum.c: 1 220 154 types (2/55/1030/12815/86790/303002/500385/316075), sha256 equal to the lab manifest.
- typedp.c σ₁ = 8 with base: root failures only K₄+p₀², K₄+2p₀p₁; pair peels 29/126/684/4030/10797 (c = 3..7); 0 mismatches vs R47. ≈ 7 min.
- σ₁ = 26 with base: same; 0 mismatches.
- σ₁ = 8, no base bound: same two root failures only; pair peels 5/10/41/332/2678/15473/30634 (c = 1..7); 4 types need triple peels; none quadruple. 1222 s.
- realcheck.c: all 6435 7-sets with 8 ≤ max ≤ 16, 4.30e8 windows, exact max h: 0 violations of six DP variants; tight on 5313; slack+1 control fails on every set.
- realg2.c: 7000 random real Γ₂ sets: real floors ≤ type floors ≤ σ₁ = 8 root on all.
Compute ≈ 1.05 core-hours, nice 19.

## Not checked by refB
NF / NF2′ / NF7, SM, ST and the reduction (refA checked these); OE; Corollary K₄ (black box; refA checked it); Theorem S; Cascade;
part-B enumerators and per-M settlements; Part A's computations (MF, F, BB). 441–447 skipped (closed separately in low447/).
