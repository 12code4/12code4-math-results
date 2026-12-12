#!/bin/sh
# Checker's programs, in order.  Needs: pip install -r requirements.txt  (gmpy2, sympy with mpmath, numpy).
# Run from problems/polycubes/src/check2.  About 5 minutes on one core.
set -e
C=../../results/certs-d2-12.json
echo "== 1. certificates d=2..12, checker's exact verifier"; python3 verify_certs.py $C
echo "== 2. validity lemma on enumerated animals";            python3 grammar2.py animals
echo "== 3. exact numbers of grammar trees vs animal counts"; python3 grammar2.py counts
echo "== 4. certificates on reachable node types, geometric sums, d<=5"; python3 grammar2.py cert $C 5
echo "== 5. Lemma T: closed form vs finite sums (exact)";     python3 uniform2.py identity
echo "== 6. symbolic c_2(a,b) and the condition";             python3 uniform2.py symbolic
echo "== 7. Lemma C";                                         python3 uniform2.py lemmaC
echo "== 8. Taylor coefficients c_0..c_8";                    python3 series2.py 8
echo "== 9. exact F_d/(Wq) against the two-term bound, d=2..600"; python3 uniform2.py perd 2 600
echo "== 10. Taylor polynomial + hand tail, (0,1/26], R=1/13, N=40"; python3 uniform2.py tail 40 13 26 15
echo "== 11. same, (0,1/10], R=1/6, N=90";                    python3 uniform2.py tail 90 6 10 15
echo "== 12. grammar growth rate d=2..4 (floats)";            python3 grammar_rate2.py $C 4
