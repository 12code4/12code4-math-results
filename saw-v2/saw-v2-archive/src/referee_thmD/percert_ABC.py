"""Referee: per-d exact CW certificates for Theorems A (k=6, d<5), B (k=8, d<48), C (k=10, d<83),
own automaton built at each concrete d (dcap=d). d with RHS >= 2d-1 are trivial (c_n <= 2d(2d-1)^{n-1})."""
import numpy as np
from fractions import Fraction as Fr
from auto import build
TH = {'A': (6, [-1, -1, -3, 14], 5), 'B': (8, [-1, -1, -3, -16, 149], 48), 'C': (10, [-1, -1, -3, -16, -102, 2131], 83)}
cache = {}
for name, (k, coef, d0) in TH.items():
    bad = []; triv = []; worst = None
    for d in range(2, d0):
        t = Fr(1, 2 * d); L = 2 * d + sum(c * t ** i for i, c in enumerate(coef))
        if L >= 2 * d - 1:
            triv.append(d); continue
        st, u, f, r, c = build(k, dcap=min(d, k // 2 + 1))
        n = len(st); f = np.array(f); u = np.array(u); has = f >= 0
        rows = np.concatenate([r, np.nonzero(has)[0]]); cols = np.concatenate([c, f[has]])
        w = np.concatenate([np.ones(len(r), np.int64), (2 * d - 2 * u[has]).astype(np.int64)])
        v = np.ones(n)
        for i in range(3000):
            y = np.bincount(rows, weights=w * v[cols], minlength=n); v = y / y.max()
        x = np.maximum(np.ceil(v * 2.0 ** 40).astype(np.int64), 1)
        Mx = np.zeros(n, np.int64); np.add.at(Mx, rows, w * x[cols])
        ok = bool((Mx.astype(object) * L.denominator <= x.astype(object) * L.numerator).all())
        if not ok: bad.append(d)
        marg = float(L) - float((Mx / x).max())
        worst = marg if worst is None else min(worst, marg)
    print(f"Theorem {name} (k={k}): d=2..{d0-1}: trivial(RHS>=2d-1) {triv}; CW-certified all others: {not bad} (fail {bad}); min margin {worst}")
