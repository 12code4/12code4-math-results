"""Independent two-sided bracket of B_l(x) for the beam referee (Claude, 2026-11-26).

Shares no code or encoding with bridges_tm.c / bridges_beam.c / bridges_tm.py / referee_bridges.py.

Model.  Strip of heights 0..l, infinite in the horizontal direction t.  A span-l bridge is a
self-avoiding path whose endpoint S is the only occupied site at height 0 and whose other endpoint
E is at height l; weight x^(#edges); counted modulo horizontal translation (leftmost occupied
column = 0).  (Check: B_1 = x + 2x^2/(1-x) = x(1+x)/(1-x).)

Transfer.  Whole columns.  The state between columns t-1 and t lists, for each height, the
horizontal edge crossing the cut (or none) with a label: 'S' / 'E' (the segment on the left ends at
S / E) or an arc number (the two ends of a segment that lies to the left).  A column is a choice of
vertical edges in column t and right edges to column t+1; connectivity is resolved with a
union-find, so no planarity/parenthesis assumption is used.  Degree constraints: height 0: only S
(degree 1, vertical edge); heights 1..l-1: degree 0 or 2; height l: degree 0, 1 (= E) or 2.
A component with no right edge must contain S and E and be the only component: the path is
complete and its weight is a completion.  The output state 'empty' is deleted after every column
(the leftmost column is occupied; from column 1 on, an empty incoming state would also mean a
disconnected path).

Arithmetic.  x = p / 2^k exactly (the double x_c).  Values are integers in fixed point 2^-PREC;
the lower pass floors and the upper pass ceils every product (sums are exact), so lo <= true <= hi.
Tail: Lemma 4 (f_{t+1}^hi <= theta f_t^lo componentwise, theta < 1 => tail <= c_t^hi theta/(1-theta)),
evaluated in exact Fractions.

Usage: python3 referee_beam_indep.py LMAX XHEX [LMIN]
Prints for every l <= LMAX: BRACKET l lo_num/den hi_num/den (as decimals and exact hex-free ints).
"""
import sys
from fractions import Fraction

PREC = 240


def find(par, a):
    while par[a] != a:
        par[a] = par[par[a]]
        a = par[a]
    return a


def canon(lab):
    """canonical relabelling of arc numbers by first appearance"""
    m, out = {}, []
    for v in lab:
        if isinstance(v, int) and v > 0:
            if v not in m:
                m[v] = len(m) + 1
            out.append(m[v])
        else:
            out.append(v)
    return tuple(out)


def column_moves(state, l):
    """all ways to fill one column given the incoming state; yields (out_state or None, nedges)"""
    res = []
    n = l + 1
    # choose v[h] (edge h--h+1, h < l) and r[h] (right edge at h; r[0] = 0) site by site
    v = [0] * n
    r = [0] * n

    def rec(h):
        if h == n:
            res.append(resolve(state, v, r, l))
            return
        inn = 1 if state[h] != 0 else 0
        below = v[h - 1] if h > 0 else 0
        for vh in ((0, 1) if h < l else (0,)):
            for rh in ((0, 1) if h > 0 else (0,)):
                d = inn + below + vh + rh
                if h == 0:
                    if d not in (0, 1) or (d == 1 and vh != 1):
                        continue
                elif h < l:
                    if d not in (0, 2):
                        continue
                else:
                    if d > 2:
                        continue
                v[h] = vh
                r[h] = rh
                rec(h + 1)
        v[h] = 0
        r[h] = 0

    rec(0)
    return [x for x in res if x is not None]


def resolve(state, v, r, l):
    n = l + 1
    # nodes: sites 0..n-1, incoming segments n + label-id
    par = list(range(3 * n + 4))
    hasS = [0] * len(par)
    hasE = [0] * len(par)
    segnode = {}
    nxt = n
    for h in range(n):
        s = state[h]
        if s == 0:
            continue
        if s not in segnode:
            segnode[s] = nxt
            if s == 'S':
                hasS[nxt] = 1
            if s == 'E':
                hasE[nxt] = 1
            nxt += 1
    inS = 'S' in segnode
    inE = 'E' in segnode

    def union(a, b):
        ra, rb = find(par, a), find(par, b)
        if ra == rb:
            return False
        par[ra] = rb
        hasS[rb] += hasS[ra]
        hasE[rb] += hasE[ra]
        return True

    occ = [0] * n
    nedges = 0
    newS = newE = 0
    for h in range(n):
        inn = 1 if state[h] != 0 else 0
        d = inn + r[h] + v[h] + (v[h - 1] if h > 0 else 0)
        occ[h] = d > 0
        if d == 1:
            if h == 0:
                newS = 1
                hasS[h] += 1
            elif h == l:
                newE = 1
                hasE[h] += 1
            else:
                return None
    if (newS and inS) or (newE and inE):
        return None
    for h in range(n):
        if state[h] != 0:
            if not union(h, segnode[state[h]]):
                return None
    for h in range(l):
        if v[h]:
            nedges += 1
            if not union(h, h + 1):
                return None                     # cycle
    for h in range(n):
        nedges += r[h]
    # components
    comps = {}
    for h in range(n):
        if occ[h]:
            comps.setdefault(find(par, h), []).append(h)
    for s, nd in segnode.items():
        comps.setdefault(find(par, nd), [])
    if not comps:
        return ('EMPTY', nedges)
    rights = {c: [h for h in range(n) if r[h] and find(par, h) == c] for c in comps}
    closed = [c for c in comps if not rights[c]]
    if closed:
        if len(comps) != 1:
            return None
        c = closed[0]
        if hasS[c] == 1 and hasE[c] == 1:
            return ('DONE', nedges)
        return None
    out = [0] * n
    arc = 0
    for c in comps:
        rs = rights[c]
        ends = len(rs) + hasS[c] + hasE[c]
        if ends != 2:
            return None                         # cannot happen for a path; defensive
        if len(rs) == 2:
            arc += 1
            for h in rs:
                out[h] = arc
        elif hasS[c]:
            out[rs[0]] = 'S'
        else:
            out[rs[0]] = 'E'
    return (canon(out), nedges)


def build(l):
    start = tuple([0] * (l + 1))
    idx = {start: 0}
    states = [start]
    trans = []        # per source: list of (dst, e)
    comp = []         # per source: list of e
    i = 0
    while i < len(states):
        st = states[i]
        tl, cl = [], []
        for out, e in column_moves(st, l):
            if out == 'EMPTY':
                continue                        # deleted: leftmost column occupied / connected
            if out == 'DONE':
                cl.append(e)
                continue
            if out not in idx:
                idx[out] = len(states)
                states.append(out)
            tl.append((idx[out], e))
        trans.append(tl)
        comp.append(cl)
        i += 1
    return states, trans, comp


def bracket(l, xhex, maxcols=4000, rtol=Fraction(1, 10 ** 17)):
    xf = Fraction(float.fromhex(xhex))
    p, q = xf.numerator, xf.denominator
    k = q.bit_length() - 1
    assert q == 1 << k
    states, trans, comp = build(l)
    ns = len(states)
    emax = max([e for tl in trans for _, e in tl] + [e for cl in comp for e in cl])
    pw = [p ** e for e in range(emax + 1)]
    one = 1 << PREC
    lo = [0] * ns
    hi = [0] * ns
    lo[0] = hi[0] = one
    Plo = Phi = 0
    for t in range(maxcols):
        nlo = [0] * ns
        nhi = [0] * ns
        clo = chi = 0
        for s in range(ns):
            a, b = lo[s], hi[s]
            if b == 0:
                continue
            for d, e in trans[s]:
                sh = k * e
                nlo[d] += (a * pw[e]) >> sh
                nhi[d] += -((-(b * pw[e])) >> sh)
            for e in comp[s]:
                sh = k * e
                clo += (a * pw[e]) >> sh
                chi += -((-(b * pw[e])) >> sh)
        Plo += clo
        Phi += chi
        if t >= 1 and (t % 8 == 0 or t >= maxcols - 1):
            # Lemma 4 on the new vector vs the previous (lo) one; max ratio by integer cross-products
            bn, bd = 0, 1
            bad = False
            for s in range(ns):
                if nhi[s]:
                    if lo[s] == 0:
                        bad = True
                        break
                    if nhi[s] * bd > bn * lo[s]:
                        bn, bd = nhi[s], lo[s]
            th = Fraction(bn, bd)
            if not bad and th < 1:
                tail = Fraction(chi, one) * th / (1 - th)
                if tail < rtol * Fraction(Plo, one):
                    return dict(l=l, states=ns, cols=t + 1, lo=Fraction(Plo, one),
                                hi=Fraction(Phi, one) + tail, theta=th)
        lo, hi = nlo, nhi
    raise RuntimeError('no tail certificate')


def main():
    lmax = int(sys.argv[1])
    xhex = sys.argv[2]
    x = Fraction(float.fromhex(xhex))
    b1 = x * (1 + x) / (1 - x)
    r1 = bracket(1, xhex)
    print(f"# referee_beam_indep.py  x={xhex}  PREC={PREC}")
    print(f"CHECK l=1: closed form {float(b1):.17g}  in bracket: {r1['lo'] <= b1 <= r1['hi']}")
    lmin = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    for l in range(lmin, lmax + 1):
        r = bracket(l, xhex)
        print(f"BRACKET {l} states={r['states']} cols={r['cols']} lo={r['lo'].numerator}/{r['lo'].denominator} "
              f"hi={r['hi'].numerator}/{r['hi'].denominator}  # lo~{float(r['lo']):.17g} "
              f"width~{float((r['hi'] - r['lo']) / r['lo']):.2e} theta~{float(r['theta']):.4f}")
        sys.stdout.flush()


if __name__ == '__main__':
    main()
