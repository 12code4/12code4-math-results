# Referee spot-check of Lemma C: every a in GS(M; 2n-2) satisfies ((2n-1)a)^2 * 2n > M^3.
# Uses the GS enumerator of ../band050/induct_lp_gs.py (independent of gsdata.py), copied inline without the LP part.
import sys, random
sys.path.insert(0, '../band050')
import importlib.util, types
src = open('../band050/induct_lp_gs.py').read().split('def demand')[0]
src = src.replace('import numpy as np', '').replace('from scipy.optimize import linprog', '')
g = {}; exec(src, g); gs_list = g['gs_list']
fails = tot = 0; mn = 9
for n in (10, 14, 18, 24):
    for M in random.Random(n).sample(range(max(8, n*n//3), 3*n*n), 12):
        for a in gs_list(M, 2*n-2):
            tot += 1
            lhs = ((2*n-1)*a)**2*2*n
            if lhs <= M**3: fails += 1
            mn = min(mn, lhs/M**3)
print('elements', tot, 'failures', fails, 'min ratio', round(mn, 4))
