#!/usr/bin/env python3
"""A3: recompute ALL loop weights w(R(s), b) of a stored certificate with our own Green
function (green.py, ~34-digit mpmath quadrature) and our own Schur-complement code
(loopw.py, Arb linear algebra with an assumed radius CRAD on every Green value), compare
with the stored w_up, and re-run the exact Collatz-Wielandt test with OUR weights (upper
ends) and OUR automaton (each allowed step separately, no merging), against the stored
x and lambda.
Usage: python3 a3_weights.py DIR
"""
import sys, gzip, json, time
from fractions import Fraction
import mpmath
from mpmath import mpf
sys.path.insert(0, '/mnt/project-files/saw-v2-checks/checker')
from green import Green
from loopw import EdgeGreen
from a2_automaton import parse_word, build, taboo, allowed, vec, canon

CRAD = mpf(10) ** -30


def frac_of(s):
    return Fraction(s)


def main(dirn):
    meta = json.load(open(dirn + '/meta.json'))
    d, k, p, SH = meta['d'], meta['k'], meta['p'], meta['SH']
    lam = Fraction(int(meta['lambda_num']), int(meta['lambda_den']))
    lines = gzip.open(dirn + '/states.txt.gz', 'rt').read().split('\n')[:meta['states']]
    st = [parse_word(l, d) for l in lines]
    sidx = {w: i for i, w in enumerate(st)}
    x = [int(l) for l in gzip.open(dirn + '/x.txt.gz', 'rt').read().split() if l.strip()]
    W = {}
    for l in gzip.open(dirn + '/weights.txt.gz', 'rt'):
        if l.strip():
            i, e, h = l.rstrip('\n').split('\t')
            W[(int(i), tuple(int(c) for c in e.split(',')))] = float.fromhex(h)
    g = Green(d, 2 * k + 3, nodes=40)
    eg = EdgeGreen(d, mpf(1) / (2 * d - 1), g.C, crad=CRAD, prec=160)
    t0 = time.time()
    n_bad = 0
    rel = []
    maxrad = 0
    row = [0] * len(st)
    out = open(f'a3_weights_d{d}_k{k}.tsv', 'w')
    out.write('state\tstep\tmy_mid\tmy_rad\tstored_w_up\trel_excess\n')
    for i, w in enumerate(st):
        A = taboo(w, d)
        steps = [(b, vec(b, d)) for b in allowed(w, d)]
        ws = eg.loop_weights(A, [v for _, v in steps])
        for b, v in steps:
            ball = ws[v]
            mid = Fraction(ball.mid().str(45, radius=False))
            rad = Fraction(ball.rad().str(5, radius=False)) if ball.rad() != 0 else Fraction(0)
            up = mid + rad + Fraction(1, 10 ** 40)
            stored = Fraction(W[(i, v)])
            if stored < up:
                n_bad += 1
            r = (stored - mid) / mid
            rel.append(float(r))
            maxrad = max(maxrad, float(rad / mid))
            out.write(f'{i}\t{",".join(map(str, v))}\t{ball.mid().str(30, radius=False)}\t{float(rad):.2e}\t{W[(i, v)].hex()}\t{float(r):.3e}\n')
            # CW row with our own weights and our own successor
            num, den = up.numerator, up.denominator
            wi = -((-(num ** p) << SH) // den ** p)
            dst = sidx[canon((w + (b,))[-k:])]
            row[i] += wi * x[dst]
        if i % 100 == 0:
            print(f'  state {i}/{len(st)}  {time.time()-t0:.0f}s', flush=True)
    out.close()
    ok = all(row[s] * lam.denominator <= lam.numerator * (x[s] << SH) for s in range(len(st)))
    worst = min(Fraction(lam.numerator * (x[s] << SH), lam.denominator * row[s]) for s in range(len(st)) if row[s])
    rel.sort()
    print(f'd={d} k={k} p={p}: {len(rel)} weights recomputed in {time.time()-t0:.0f}s')
    print(f'  max relative radius of our balls (given CRAD=1e-30 on Green values): {maxrad:.2e}')
    print(f'  stored w_up < our upper end: {n_bad} cases')
    print(f'  relative excess (stored - ours)/ours: min {rel[0]:.3e}, median {rel[len(rel)//2]:.3e}, max {rel[-1]:.3e}')
    print(f'  CW with OUR weights (upper ends), OUR unmerged transitions, stored x and lambda: holds = {ok}; '
          f'min_s lambda x_s/(Tx)_s = {float(worst):.15f}')
    return ok and n_bad == 0


if __name__ == '__main__':
    print('A3 OK' if main(sys.argv[1]) else 'A3 FAIL')
