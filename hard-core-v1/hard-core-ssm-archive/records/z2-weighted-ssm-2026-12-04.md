# Z² hard-core: degree-weighted SSM criterion on the pruned tree (2026-12-04)

Machine: cloud container, 4 cores, 15 GB. Code: `src/pt_kill_w.c` (= pt_kill.c + WOPT/WCERT/DUMP modes),
`src/ssm/xi_bounds.py`. Rank 201 (L < R < S) throughout. Theory: `notes/free-tree-proof.md` (Theorem 2 and
the "integer-degree refinement" / "possible further gain" paragraphs; Entry 3 of the journal).

## Plain ladder (unweighted), new point
| k | states | certified Δ′ ≤ | λ_c(Δ′) | wall time |
|---|---|---|---|---|
| 26 | 93,605,397 | 2.4336054428 | 2.5285 | 6 m 02 s (2 threads), ≈ 5 GB |

## Criterion
α_q(d) = max_{k ≤ d} ξ_q(k), ξ_q(k) = k^{q−1} sup_{t∈(0,1)} (t F/(1+F))^{q/2}, F = λ(1−t)^k.
SSM at λ if ρ(diag(α_q(deg s)) M) < 1 for some q ∈ (1, 2], M = automaton of the pruned tree, deg s = out-degree.

## Float search, q = 1.6118 (heuristic: float64)
| k | plain λ_c(Δ′) | uniform integer-degree (Δ′·α_q(3) < 1, q optimised) | degree-weighted λ* |
|---|---|---|---|
| 16 | 2.4842 | 2.5000 | 2.5077 (q opt 1.6124) |
| 20 | 2.5072 | 2.5232 | 2.5310 (q opt 1.6118) |
| 22 | 2.5156 | – | 2.5394 |
| 24 | 2.5226 | – | 2.5464 |
| 26 | 2.5285 | – | 2.5524 |

## Exact certificates [verified: exact integer arithmetic on every state]
q = 8059/5000. Upper bounds P_d/2^40 for α_q(d) from `xi_bounds.py` (rational branch and bound for sup h,
mpmath interval arithmetic for the powers). Check: diag(P_d/2^40) M x ≤ (1 − 2^−20) x for an integer x > 0.
| k | λ | P_1, P_2, P_3 (= P_4) | max ratio | result | wall |
|---|---|---|---|---|---|
| 22 | 1269/500 = 2.538 | 423153783907, 451225629955, 451249194180 | 0.9997387 | PASS | < 1 min |
| 24 | 509/200 = 2.545 | 423653185879, 451804780486, 451848427624 | 0.9997339 | PASS | ≈ 1.5 min |
| 26 | 51/20 = 2.55 | 424009119343, 452217642829, 452275645492 | 0.9995556 | PASS | ≈ 5 min |
| 22 | 2.545 (control) | 423653185879, 451804780486, 451848427624 | 1.0010503 | FAIL (expected) | |
| 26 | 51/20 = 2.55, inflated P (cover the non-symmetric patterns) | 424009119343, 452308086358, 452366100622 | 0.9997511 | PASS | 5 m 40 s |

## Non-symmetric patterns (replaces SSŠY Lemma 4.1) [verified]
`src/ssm/sym_check.py 51/20 8059/5000 452308086358/2^40 452366100622/2^40`: rigorous 2-D interval branch and bound of
Ψ^{(j)}(x,y) = G(λ(1−x)^j(1−y))^{q/2}(j x^p + y^p)^{q/a} on [0,1]², p = a/2, a = q/(q−1).
| j | covers | target | boxes | best value found | result |
|---|---|---|---|---|---|
| 1 | d = 2, 3 | 0.411371808 | 118,860 | 0.4112895 (= ξ(2)) | PASS |
| 2 | d = 3 | 0.411424572 | 223,884 | 0.4113422 (= ξ(3)) | PASS |
Runtime 59 s (cloud, 1 core). The reduction to these two families is Lemma 2.1′ of notes/free-tree-proof.md [proved].

ξ_q(k) is nondecreasing in λ at fixed q (F/(1+F) increases with λ), so each certificate covers every λ ≤ its λ.

## What the certificates prove
SSM for the hard-core model on Z² for all λ ≤ 2.55, resting on
1. Theorem 2 of notes/free-tree-proof.md with the per-node factor α_q(d_w) [proved in the note, unrefereed];
2. Lemma 2.1′ (own reduction to two 2-parameter families [proved]) plus the interval check above [verified];
   this replaces SSŠY Lemma 4.1, and Lemma 4.3 is not used by the weighted criterion;
3. the automaton accepting every free walk (independently re-implemented, counts and bounds match to k = 22);
4. the certificate with inflated P (last row of the table).
No external lemma is used any more. Unrefereed; the k = 26 certificate itself has not been rechecked by a second program.
