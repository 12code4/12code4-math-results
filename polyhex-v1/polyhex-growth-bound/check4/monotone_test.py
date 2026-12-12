"""Numerical illustration of the nesting monotonicity (REPORT.md, section 1.4):
for nested windows W1 c W2 c W3 c W4 with the same order and lossless exit
restriction, the grammar series must decrease coefficientwise."""
import os, tempfile
from grammar import ball, PAPER_ORDER
import cdag
W4 = ball(2) + [c for c in ball(3) if c not in ball(2) and (c[0] >= 1 or c[0] + c[1] >= 2)]
fam = [ball(1), ball(2), ball(2) + [(3, 0), (3, -1), (2, 1), (3, -2), (1, 2)], W4]
prev = None
for W in fam:
    d = tempfile.mkdtemp()
    cdag.write_config(d + '/cfg', PAPER_ORDER, W)
    cdag.run_gbuild(d + '/cfg', d + '/o')
    S, info = cdag.load(d + '/o')
    s = S.series(10)[S.root_var][1:]
    print(len(W), 'cells', info['meta']['nvars'], 'vars', s)
    if prev:
        assert all(a <= b for a, b in zip(s, prev))
    prev = s
print('coefficientwise decreasing: OK')
