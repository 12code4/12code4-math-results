Two further implementations of the row certificate of Lemma F (Part III), written separately from the
definitions, with their own constraint generation. Neither is needed for the proof; they check row_certificate.py.
  lp_b/  own formulation and its own all-integer (fraction-free) simplex; every dual vector is re-verified in
         exact rational arithmetic. lp.py; outputs lp_2_99.* (2 <= M <= 99: the certificate fails exactly at
         M in {12-15, 24-35, 48-63, 72-99}), lp_100_1500.*, lp_1501_2400.* (no failure), lp_table_100_2400.txt.
  lp_c/  all d <= M/q (not only divisibility-maximal ones); the LP is solved in floating point (scipy/HiGHS),
         and in rowlp_exact_own.py the dual is rounded to rationals and verified exactly (weak duality).
         rowlp_own.py is the floating-point screen. Outputs out_rowexact_*.txt (100 <= M <= 2400, exact) and
         out_rowlp_*.txt.
