# Fresh checker of the airtight pass (2026-12-06)

Written from the text of the release build a4f0a995, not from the lab's programs.
- rowD.py: evaluator of (C1)/(C2) of row D_q^{e_x} (rowsS22), mpmath intervals at 60 digits; option b_half
  switches the released "b* >= 1/2" test on or off.
- fracD.py: exact-rational evaluator of the same conditions.
- runA.py, runA2.py: drivers (thresholds of Table r22:tab; D2k3 at c=1/2: pass at 39,361 with (249/100, 0),
  all 2255 grid points false at 39,360).
- poly055.py: small helper for the 0.55 band check.
- p1/: Part I checks of the main paper (R0 table, Q_d failures, Lemma dVV, n = 15 GS/TV values, Appendix A).
Scripts may name scratch paths of the run; the report is results/hall_dec3/airtight_checker/REPORT.md.
