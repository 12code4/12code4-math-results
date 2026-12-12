"""Fable referee: an independent transfer matrix for multi-class bridges on a periodic lattice.

Written from the definitions (bridge, strip, t0-normalisation) without reading the state encoding of
bridges_per.c beyond its header comment.  Differences from the code under review: processing order
(s, y, x) instead of (s, h, x); no "useless FREE -> BLK" pruning (states are not merged); fragments are
kept as explicit end pairs; directed-rounding Decimal arithmetic (160 digits, ROUND_FLOOR / ROUND_CEILING
contexts) instead of FPU rounding modes; its own Lemma-4 tail check in exact rationals.

Modes
  series LAT A B SC SD [--off ..] --wmax W --nmax N        exact b_{n,W}^{ij} (prints SER lines)
  eval   LAT A B SC SD [--off ..] --wmax W --cert FILE     rigorous intervals for B_W^{ij}(x_c) at the
                                                           x_c of a certificate file, compared with its
                                                           CERT brackets [Plo, Phi + chi*theta/(1-theta)]
"""
import argparse
import itertools
import math
import os
import sys
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_fable import Lattice, Height, parse_off  # noqa: E402


class Strip:
    """Strip {h0 < h <= h0+W} plus the class-i vertices at height h0, one t0-period = one block."""

    def __init__(self, lat, h, sc, sd, i, W):
        self.lat, self.h, self.i, self.W = lat, h, i, W
        a, b = h.a, h.b
        g = math.gcd(a, b)
        t0 = (-lat.N * b // g, lat.N * a // g)
        S0 = sc * t0[0] + sd * t0[1]
        if S0 < 0:
            t0, S0 = (-t0[0], -t0[1]), -S0
        assert S0 > 0 and a * sd - b * sc != 0
        self.t0, self.S0 = t0, S0
        self.h0 = h(lat.pos[i])
        det = a * sd - b * sc
        self.s = lambda v: sc * v[0] + sd * v[1]
        omin, omax = min(h.off), max(h.off)
        xs, ys = [], []
        for hh in (self.h0 - omax, self.h0 + W - omin):
            for ss in (0, S0):
                xs.append(Fraction(sd * hh - b * ss, det)); ys.append(Fraction(-sc * hh + a * ss, det))
        x0, x1 = math.floor(min(xs)) - 1, math.ceil(max(xs)) + 1
        y0, y1 = math.floor(min(ys)) - 1, math.ceil(max(ys)) + 1
        verts = [(x, y) for x in range(x0, x1 + 1) for y in range(y0, y1 + 1)
                 if self.instrip((x, y)) and 0 <= self.s((x, y)) < S0]
        verts.sort(key=lambda v: (self.s(v), v[1], v[0]))      # processing order (s, y, x)
        self.verts = verts
        P = self.P = len(verts)
        index = {v: q for q, v in enumerate(verts)}
        self.nb = [[] for _ in range(P)]
        for q, v in enumerate(verts):
            for w in lat.nbrs(v):
                if not self.instrip(w):
                    continue
                R = self.s(w) // S0
                wl = (w[0] - R * t0[0], w[1] - R * t0[1])
                dg = R * P + index[wl] - q
                assert dg != 0
                self.nb[q].append(dg)
        D = max((abs(dg) for q in range(P) for dg in self.nb[q]), default=0)
        self.D = D
        self.sc = [h(v) == self.h0 for v in verts]
        self.top = [h(v) == self.h0 + W for v in verts]
        self.cls = [lat.clsof(v) for v in verts]
        for q in range(P):
            assert not self.sc[q] or self.cls[q] == i
        self.front = []
        for p in range(P + 1):
            fl = [gg for gg in range(p - D, p) if any(gg + dg >= p for dg in self.nb[gg % P])]
            self.front.append(fl)
        assert self.front[P] == [gg + P for gg in self.front[0]], 'frontier not periodic'

    def instrip(self, v):
        c = self.lat.clsof(v)
        if c is None:
            return False
        hv = self.h(v)
        return (self.h0 < hv <= self.h0 + self.W) or (hv == self.h0 and c == self.i)

    # ------------------------------------------------------------ transitions
    def step(self, p, state):
        """Process vertex p from `state` (slots over front[p], specials per label).
        Returns (transitions [(newstate, e)], completions [(j, e)])."""
        F, G, P = self.front[p], self.front[p + 1], self.P
        slots, specials = state
        n = len(F)
        frag0 = {}
        for j, c in enumerate(slots):
            if isinstance(c, int):
                frag0.setdefault(c, []).append(j)
        for lab, sp in enumerate(specials):
            if sp is not None:
                frag0.setdefault(lab, []).append(sp)
        for ends in frag0.values():
            assert len(ends) == 2
        early = []
        for dg in self.nb[p]:
            if dg < 0:
                j = F.index(p + dg)
                if slots[j] != 'X':
                    early.append(j)
        cap = 1 if self.sc[p] else 2
        subsets = [()] + [(j,) for j in early]
        if cap == 2:
            subsets += [(j, k) for j, k in itertools.combinations(early, 2)]
        gmap = {}                       # working index -> new slot index
        for t, gg in enumerate(G):
            gmap[n if gg == p else F.index(gg)] = t
        trans, comps = [], []
        for Q in subsets:
            st = list(slots) + ['F']
            fr = {lab: list(ends) for lab, ends in frag0.items()}
            nxt = [max(fr) + 1 if fr else 0]
            newly = set()

            def add_edge(a, b):
                ta, tb = st[a], st[b]
                if ta == 'F' and tb == 'F':
                    lab = nxt[0]; nxt[0] += 1
                    fr[lab] = [a, b]; st[a] = st[b] = lab; newly.update((a, b))
                elif ta == 'F' or tb == 'F':
                    if ta != 'F':
                        a, b = b, a
                    lab = st[b]; ends = fr[lab]; ends[ends.index(b)] = a
                    st[b] = 'X'; newly.discard(b); st[a] = lab; newly.add(a)
                else:
                    la, lb = ta, tb
                    if la == lb:
                        return False
                    ea, eb = fr[la], fr[lb]
                    oa = ea[1] if ea[0] == a else ea[0]
                    ob = eb[1] if eb[0] == b else eb[0]
                    fr[la] = [oa, ob]; del fr[lb]
                    if isinstance(ob, int):
                        st[ob] = la
                    st[a] = st[b] = 'X'; newly.discard(a); newly.discard(b)
                return True

            if not all(add_edge(n, q) for q in Q):
                continue
            nl = sorted(newly)
            opts = []
            for v in nl:
                q = p if v == n else F[v] % P
                if self.sc[q]:
                    opts.append(['S'])
                elif self.top[q]:
                    opts.append([None, ('E', self.cls[q])])
                else:
                    opts.append([None])
            for combo in itertools.product(*opts):
                st2 = list(st)
                fr2 = {lab: list(ends) for lab, ends in fr.items()}
                for v, o in zip(nl, combo):
                    if o is None:
                        continue
                    lab = st2[v]; ends = fr2[lab]; ends[ends.index(v)] = o; st2[v] = 'X'
                allends = [e for ends in fr2.values() for e in ends]
                if sum(e == 'S' for e in allends) > 1 or sum(isinstance(e, tuple) for e in allends) > 1:
                    continue
                closed = [lab for lab, ends in fr2.items() if not any(isinstance(e, int) for e in ends)]
                if closed:
                    if len(fr2) != 1:
                        continue                            # a closed S-E path plus other fragments: dead
                    ends = fr2[closed[0]]
                    j = [e for e in ends if isinstance(e, tuple)][0][1]
                    comps.append((j, len(Q)))
                    continue
                if any(isinstance(st2[v], int) and v not in gmap for v in range(n + 1)):
                    continue                                # an open end leaves the frontier
                if p == P - 1 and not fr2:
                    continue                                # normalisation: first edge in block 0
                newslots, relab = ['F'] * len(G), {}
                for v in sorted(gmap, key=gmap.get):
                    c = st2[v]
                    if isinstance(c, int):
                        if c not in relab:
                            relab[c] = len(relab)
                        c = relab[c]
                    newslots[gmap[v]] = c
                sp2 = [None] * len(relab)
                for lab, L in relab.items():
                    s = [e for e in fr2[lab] if not isinstance(e, int)]
                    assert len(s) <= 1
                    sp2[L] = s[0] if s else None
                trans.append(((tuple(newslots), tuple(sp2)), len(Q)))
        return trans, comps


class TM:
    def __init__(self, strip):
        self.st = strip
        P = strip.P
        self.states = [dict() for _ in range(P)]      # state -> index
        self.keys = [[] for _ in range(P)]
        self.edges = [[] for _ in range(P)]           # (src, dst, e)
        self.comps = [[] for _ in range(P)]           # (src, j, e)
        init = (('F',) * len(strip.front[0]), ())
        self.states[0][init] = 0; self.keys[0].append(init)
        self.init = 0
        done = [0] * P
        changed = True
        while changed:
            changed = False
            for p in range(P):
                q = (p + 1) % P
                while done[p] < len(self.keys[p]):
                    i = done[p]; done[p] += 1; changed = True
                    trans, comps = strip.step(p, self.keys[p][i])
                    for ns, e in trans:
                        if ns not in self.states[q]:
                            self.states[q][ns] = len(self.keys[q]); self.keys[q].append(ns)
                        self.edges[p].append((i, self.states[q][ns], e))
                    for j, e in comps:
                        self.comps[p].append((i, j, e))
        self.nstates = sum(len(k) for k in self.keys)
        self.nedges = sum(len(e) for e in self.edges)

    # exact series by length ---------------------------------------------------------------
    def series(self, nmax):
        C = self.st.lat.C
        cnt = [[0] * (nmax + 1) for _ in range(C)]
        vec = {self.init: [1] + [0] * nmax}
        for _ in range(100000):
            for p in range(self.st.P):
                out = {}
                for s, d, e in self.edges[p]:
                    f = vec.get(s)
                    if f is None:
                        continue
                    g = out.get(d)
                    if g is None:
                        g = out[d] = [0] * (nmax + 1)
                    for m in range(nmax + 1 - e):
                        if f[m]:
                            g[m + e] += f[m]
                for s, j, e in self.comps[p]:
                    f = vec.get(s)
                    if f is None:
                        continue
                    for m in range(nmax + 1 - e):
                        cnt[j][m + e] += f[m]
                vec = {d: g for d, g in out.items() if any(g)}
            if not vec:
                break
        return cnt

    # rigorous intervals at x (a dyadic rational) -------------------------------------------
    def evaluate(self, x, prec=160, reltol=Fraction(1, 2 ** 90), maxrows=5000):
        """Directed-rounding Decimal arithmetic (ROUND_FLOOR for the lower pass, ROUND_CEILING for the
        upper pass, `prec` significant digits, no underflow in the exponent range used); the tail by my
        own Lemma-4 check in exact rationals.  Returns (lo[j], hi[j]) as Fractions, rows, theta."""
        C = self.st.lat.C
        cf = Context(prec=prec, rounding=ROUND_FLOOR, Emin=-999999, Emax=999999)
        cc = Context(prec=prec, rounding=ROUND_CEILING, Emin=-999999, Emax=999999)
        xd = cf.divide(Decimal(x.numerator), Decimal(x.denominator))
        assert Fraction(xd) == x, 'x not exactly representable'
        wlo = [Decimal(1), xd, cf.multiply(xd, xd)]
        whi = [Decimal(1), xd, cc.multiply(xd, xd)]
        assert Fraction(wlo[2]) <= x * x <= Fraction(whi[2])
        zero = Decimal(0)
        lo = {self.init: Decimal(1)}; hi = {self.init: Decimal(1)}
        slo, shi = [zero] * C, [zero] * C
        for row in range(maxrows):
            plo = dict(lo)
            clo, chi = [zero] * C, [zero] * C
            for p in range(self.st.P):
                olo, ohi = {}, {}
                for s, d, e in self.edges[p]:
                    if s in lo:
                        olo[d] = cf.add(olo.get(d, zero), cf.multiply(wlo[e], lo[s]))
                    if s in hi:
                        ohi[d] = cc.add(ohi.get(d, zero), cc.multiply(whi[e], hi[s]))
                for s, j, e in self.comps[p]:
                    if s in lo:
                        clo[j] = cf.add(clo[j], cf.multiply(wlo[e], lo[s]))
                    if s in hi:
                        chi[j] = cc.add(chi[j], cc.multiply(whi[e], hi[s]))
                lo, hi = olo, ohi
            for j in range(C):
                slo[j] = cf.add(slo[j], clo[j]); shi[j] = cc.add(shi[j], chi[j])
            if row < 1:
                continue
            # Lemma 4: f^hi_{R+1} <= theta f^lo_R componentwise  =>  later completions <= chi theta/(1-theta)
            theta, bad = Fraction(0), False
            for i, v in hi.items():
                if v > 0:
                    if plo.get(i, zero) > 0:
                        theta = max(theta, Fraction(v) / Fraction(plo[i]))
                    else:
                        bad = True
            if bad or theta >= 1:
                continue
            tails = [Fraction(chi[j]) * theta / (1 - theta) for j in range(C)]
            if all(tails[j] <= reltol * Fraction(slo[j]) for j in range(C)):
                return ([Fraction(slo[j]) for j in range(C)],
                        [Fraction(shi[j]) + tails[j] for j in range(C)], row + 1, theta)
        raise RuntimeError('tail certificate not reached')


# ----------------------------------------------------------------------------------- drivers
def hexf(s):
    return Fraction(float.fromhex(s))


def parse_cert(fn):
    rec = {'cert': {}, 'low': {}, 'xc': None}
    for line in open(fn, encoding='utf-8', errors='replace'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            rec['xc'] = hexf(t[1])
        elif t[0] == 'CERT':
            rec['cert'][(int(t[1]), int(t[2]), int(t[3]))] = tuple(hexf(z) for z in t[4:8])
        elif t[0] == 'LOW':
            rec['low'][(int(t[1]), int(t[2]), int(t[3]))] = hexf(t[4])
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['series', 'bracket', 'struct'])
    ap.add_argument('lat'); ap.add_argument('a', type=int); ap.add_argument('b', type=int)
    ap.add_argument('sc', type=int); ap.add_argument('sd', type=int)
    ap.add_argument('--off', default=None)
    ap.add_argument('--wmax', type=int, required=True)
    ap.add_argument('--nmax', type=int, default=10)
    ap.add_argument('--cert', default=None)
    ap.add_argument('--starts', default=None)
    args = ap.parse_args()
    lat = Lattice(args.lat)
    h = Height(lat, args.a, args.b, parse_off(args.off, lat.C))
    starts = range(lat.C) if not args.starts else [int(t) for t in args.starts.split(',')]
    print(f'# tm_fable {args.mode} {os.path.basename(args.lat)} h=({args.a},{args.b}) off={h.off} s=({args.sc},{args.sd}) Wmax={args.wmax}')
    if args.mode == 'bracket':
        rec = parse_cert(args.cert)
        x = rec['xc']
        print(f'# x_c = {x} = {float(x)!r}')
        nchk, nin, nmiss = 0, 0, 0
        maxrel = Fraction(0)
    for i in starts:
        for W in range(1, args.wmax + 1):
            try:
                st = Strip(lat, h, args.sc, args.sd, i, W)
            except AssertionError as ex:
                print(f'# i={i} W={W}: strip assertion {ex}'); raise
            # has a top vertex?
            if not any(st.top):
                continue
            tm = TM(st)
            if args.mode == 'struct':
                print(f'STRUCT i={i} W={W} P={st.P} D={st.D} states={tm.nstates} edges={tm.nedges}')
                continue
            if args.mode == 'series':
                cnt = tm.series(args.nmax)
                for j in range(lat.C):
                    if any(cnt[j]):
                        print(f'SER {i} {W} {j} ' + ' '.join(str(c) for c in cnt[j]))
                continue
            lo, hi, rows, theta = tm.evaluate(x)
            for j in range(lat.C):
                theirs = rec['cert'].get((i, W, j))
                if theirs is None and (i, W, j) in rec['low']:
                    continue                                   # top span: only a lower bound there
                if theirs is None:
                    if hi[j] != 0:
                        print(f'MISSING-NONZERO i={i} W={W} j={j}: mine [{float(lo[j])}, {float(hi[j])}] but no CERT line')
                        nmiss += 1
                    continue
                Plo, Phi, chi, th = theirs
                Bhi = Phi + chi * th / (1 - th)
                inside = Plo <= lo[j] and hi[j] <= Bhi
                nchk += 1; nin += inside
                rel = (Bhi - Plo) / Bhi if Bhi else Fraction(0)
                pos = float((lo[j] - Plo) / (Bhi - Plo)) if Bhi > Plo else float('nan')
                maxrel = max(maxrel, rel)
                print(f'CMP i={i} W={W} j={j} mine=[{float(lo[j])!r},{float(hi[j])!r}] theirs=[{float(Plo)!r},{float(Bhi)!r}] '
                      f'width_theirs={float(rel):.2e} mine_width={float((hi[j]-lo[j])/hi[j]) if hi[j] else 0:.1e} pos={pos:.3f} rows={rows} theta={float(theta):.4f} {"INSIDE" if inside else "OUTSIDE"}')
    if args.mode == 'bracket':
        print(f'# eval summary: {nchk} CERT brackets compared, {nin} contain my interval, {nchk - nin} do not; '
              f'{nmiss} nonzero values without a CERT line; max relative width of their brackets {float(maxrel):.2e}')
        sys.exit(0 if (nin == nchk and nmiss == 0) else 1)


if __name__ == '__main__':
    main()
