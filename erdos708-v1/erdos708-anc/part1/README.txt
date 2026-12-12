Ancillary files for "Erdos Problem #708: h <= 2n whenever max A >= 0.55 n^2" (J. Hernandez), Part I and Appendix A.
(J. Hernandez). Licence: CC BY 4.0 (text) and MIT (code).

Python 3 (standard library; a few cross-check scripts in qb_check/ and qb_referee/ also use sympy,
mpmath or numpy) and a C compiler for ref1114/.

quadratic_b/   checks of Section 7 (Proposition on 15 <= n <= 80):
               python3 c3_lown.py 15 80      -> results/quadratic_b/c3_lown_15_80.txt
               python3 c3_refined.py 9 31    -> results/quadratic_b/c3_refined_9_31.txt
               python3 c3_constants.py       -> constants of Lemma C3
               python3 triple_cases.py 150   -> results/quadratic_b/triple_cases_z150.txt
twoanchor/     checks of Section "Two anchors" (h <= 2n-2 for M >= n^2, n >= 15):
               python3 q1check.py 15 200     -> results/twoanchor/q1check_15_200.txt (about 35 s)
               python3 q1check.py tail       -> results/twoanchor/q1check_tail.txt (constants of the lemma for n >= 169)
               referee/: an independent implementation (q1.py, qpaper.py, lemma7.py) and the stress tests
               of the construction (construct.py, stress.py, targeted.py, diag.py); outputs in results/twoanchor/referee/.
qb_check/, qb_referee/
               two further implementations written independently from the definitions in the paper.
ref1114/       Appendix A (g(n) <= 2n for n <= 14):
               gcc -O2 -o tvmax_lag tvmax_lag.c -lm ; gcc -O2 -o tvmax_bb tvmax_bb.c
               python3 scan_ref.py <n> ./tvmax_lag   (n = 2..14; seconds)
               outputs in results/ref1114/ (RUNS.txt lists commands and runtimes).
