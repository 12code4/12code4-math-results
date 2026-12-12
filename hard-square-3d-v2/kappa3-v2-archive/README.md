# 3D hard-square entropy κ₃

κ₃ = growth constant of independent sets on Z³ (hard-core lattice gas at activity 1).
Best published: 1.4365871627266 ≤ κ₃ ≤ 1.43781634614 (Friedland–Lundow–Markström 2010).
Lab result (unrefereed by a human, unpublished, Entry 6): **κ₃ ≤ 1.4373581022** (quote 1.4373582), helical tube (7,6,3) with rotation compression, two certificates and a blind AI referee (Entry 5 had 1.4374312132 from (5,8,2)). Published result (Dec 5): **κ₃ ≤ 1.4374412710**, diagonal-layer tube (a,B) = (5,8), two independent certificates (JOURNAL Entry 2).
Paper: [paper/kappa3-upper.tex](paper/kappa3-upper.tex) (build with paper/build.sh).

- Journal: [JOURNAL.md](JOURNAL.md) · Questions: [QUESTIONS.md](QUESTIONS.md) · Plain-language: [EXPLAINER.md](EXPLAINER.md)
- Method: diagonal-layer tube bound, proof in [notes/diagonal-tube-proof.md](notes/diagonal-tube-proof.md)
- Checks: `src/indep/` (second program), `src/exact/` (third program, exact integers, (6,6)), `src/exact-mod/` (fourth program, exact integers, (5,8))
- Code: `src/diagtube.c` (power iteration + upward-rounded Collatz–Wielandt certificate), `src/root_up.py` (exact outward-rounded root)
- Related: hard-core model problem (branch claude/project-thread-l28kmr, problems/hard-core/, Entry 1 has the 3D literature and axis-torus numbers)
