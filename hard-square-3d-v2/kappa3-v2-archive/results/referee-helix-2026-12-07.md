# Fresh AI referee: helical tube bound (2026-12-07)

Referee: a fresh Claude agent that wrote none of the code or notes. Its report file could not be
written by the agent itself; this is its final report as handed back to the lead, lightly
formatted. Scripts it used are not in the repo (scratch: /home/user/referee/).

## Verdict: correct with minor fixes
The helical tube bound κ₃^{2N} ≤ λ_max(MMᵀ) holds for Γ = ⟨(a,a,0),(−c,−c,B)⟩ with B even and
any c. The code computes the right operator; nothing found invalidates the (5,8,2) plan.

## Verified by the referee with its own code
- Geometry from Z³ coordinates mod Γ: helical edge (line i, B−1)–(line i+c, 0); E line i meets
  O lines i and i−1; the O(v=1)→E(v=2) compatibility matrix equals M exactly (each period is MMᵀ).
- λ(MMᵀ) in 18 cases ((4,4,c) c=0..3, (3,6,c) c=0..2, (2,8,c) c=0,1, (5,4,c) c=0..4, plus 4 small):
  diagtube_helix agrees with the referee's float64 values to ≤ 1e-9 in λ^{1/2N}; λ is symmetric
  under c → −c (z → −z).
- |I(G_L)| = tr((MMᵀ)^L) in 14 cases with c ≠ 0, up to 40 sites (own Hermite normal form, own counter).
- Cover inequality on these lattices: all 49 index-2 sublattice covers satisfy i(H) ≤ i(G_L)²; 399
  random bipartite k-lifts (k = 2,3,4): 0 violations. Non-bipartite C₃/C₆ breaks it (18 > 16), so
  B even is essential.
- Certificate: diagtube_helix's bound ≥ helixcert's exact R ≥ λ on the same vectors; a
  round-to-nearest build gives 2116303.203 for (5,4,2), below the exact 2116303.475, the real
  (upward) build 2116304.925, so upward rounding is in force and needed; identical with 1, 2, 4 threads.
- Sign of c: diagtube_helix vectors pass helixcert's zero-on-invalid check, so the programs agree
  on sign and layout.

## Findings
- F1 (informational). Ruozzi, arXiv:1202.6035, Thm 4.1: "If f^G: {0,1}^n → R_{≥0} admits a
  log-supermodular factorization over G = (V, A), then for any k-cover H of G, Z(H) ≤ Z(G)^k."
  Factor-graph covers, non-pairwise factors allowed, nonnegative potentials. Def. 2.1 writes R_{>0};
  the ε-argument in the note covers that and is valid; the flip argument is valid. Csikvári
  (arXiv:1612.01295, eq. 6.30) restates the independent-set case. Only 2-covers are needed (chain of
  index-2 sublattices, all quotients bipartite), so Csikvári's Thm 6.4 is a second source.
- F2 (minor). The M₂ = PMP explanation is true but roundabout; base points (k,−k,0) and (k+1,−k,0)
  make the O→E step literally Mᵀ. The note said 24 cases; the log has 31. [fixed]
- F3 (minor wording). G_L must be the quotient multigraph; in the limit step the boxes must be
  pairwise non-adjacent. [fixed]
- F4 (cosmetic). Header of diagtube_helix.c said (c,c,B); the code implements (−c,−c,B). [fixed]
- F5 (moderate, write-up). "κ₃ ≤ 1.4374312" cannot be certified (the float estimate 1.4374312083 is
  above it). Honest 7-decimal figure: 1.4374313. 8 decimals need helixcert's exact R. [taken into
  the journal and status]
- F6 (low). helixcert's exactness claims hold (integer scaling, < 2^127 sum guards, 192-bit
  comparisons, exact bignum). Robustness gap: per-thread arrays assume a full thread team; guard
  with omp_set_dynamic(0) or a scanned-count check. [the certificate run used OMP_DYNAMIC=false]
- F7 (none). Nothing makes the twisted bound weaker than the untwisted one; only the untwisted case
  also has the elementary Calkin–Wilf proof.

## Taken on trust by the referee
Proofs of Ruozzi Thm 3.8/4.1 and Csikvári Thm 6.4 (statements checked, backed by the tests above);
helixcert validation sections 5–7; the (6,6) numbers; the (5,8,2) run itself.
