"""Exact-rational post-processing for src/bridges_tm.c (spec S3', notes/lower-bound-opus.md §5).

For every span L in the C output:
  * B_1 = x(1+x)/(1-x) exactly at the double x_c;
  * B_l from a CERT line: lo = P^lo, hi = P^hi + c^hi theta/(1-theta)  (Lemma 4), all endpoints
    exact dyadic rationals (printed as hex floats);
  * B_L from a LOW line: lower end only (notes §1: the top span is needed only from below);
    the LOW line may come from bridges_beam.c (comment 'BEAM K=...'): a beam-truncated lower bound
    of B_L, admissible by Lemma B of notes/entry-draft-beam.md;
  * BEAMLOW lines (bridges_beam.c --bcert): beam lower bounds of the top span at the same x as an
    exact two-sided CERT of that span; checked: beam <= exact upper end (exact rationals); the
    loss of A_L and the Kesten sum with the beamed top span are reported;
  * the interval recursion (R) in exact Fractions; check sum_{l<=L} A_l^lo >= 1  =>  mu >= 1/x_c.

Usage:
  python bridges_post.py post OUT.txt [--cert-out FILE] [--compare-proto] [--source LABEL]
  python bridges_post.py series OUT.txt        # C's b_{n,l} vs brute-force DFS (and a_{n,l} via (R))
--compare-proto recomputes every B_l interval with the Python prototype (bridges_tm.py, needs numpy)
at the C's x_c and reports the relative differences (validation item 2).
"""
import argparse
import math
import os
import sys
from fractions import Fraction


def check(cond, info):
    """Explicit certificate check: unlike assert, not stripped by python -O."""
    if not cond:
        raise ValueError(f'certificate check failed: {info!r}')

HERE = os.path.dirname(os.path.abspath(__file__))
# results/bridges_prototype_pc.txt §2 (certified with the Python prototype)
PROTO = {1: '2.414213562', 2: '2.517367275', 3: '2.558357607', 4: '2.579607528', 5: '2.592451078',
         6: '2.600986905', 7: '2.607035935', 8: '2.611526247', 9: '2.614978826', 10: '2.617707854',
         11: '2.619913584'}
PROTO_S = {2: 7, 3: 17, 4: 42, 5: 106, 6: 272, 7: 708, 8: 1865, 9: 4963, 10: 13323, 11: 36037}
PROTO_NNZ = {2: 39, 3: 144, 4: 484, 5: 1553, 6: 4849, 7: 14886, 8: 45199, 9: 136238, 10: 408601,
             11: 1221234}
JENSEN = Fraction('2.625622')


def hx(s):
    return Fraction(float.fromhex(s))


def parse(path):
    recs, structs, recheck = {}, {}, {}
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            w = line.split('#')[0].split()
            if len(w) < 2 or not w[1].isdigit():     # skip echoes of this script's own report
                continue
            if w[0] == 'XC':
                L = int(w[1])
                recs[L] = {'xc': float.fromhex(w[2]), 'cert': {}, 'low': {}, 'beam': [], 'beamlow': None}
            elif w[0] == 'CERT':
                L, l = int(w[1]), int(w[2])
                recs[L]['cert'][l] = dict(Plo=hx(w[3]), Phi=hx(w[4]), chi=hx(w[5]), theta=hx(w[6]),
                                          theta_hex=w[6], rows=int(w[7]), lo_hex=w[3], Phi_hex=w[4],
                                          chi_hex=w[5])
            elif w[0] == 'LOW':
                L, l = int(w[1]), int(w[2])
                recs[L]['low'][l] = dict(Plo=hx(w[3]), rows=int(w[4]), lo_hex=w[3])
                if 'BEAM K=' in line:
                    recs[L]['beamlow'] = line.split('BEAM ')[1].split()[0]
            elif w[0] == 'BEAMLOW':
                L = int(w[1])
                recs[L]['beam'].append(dict(K=int(w[2]), Plo=hx(w[3]), lo_hex=w[3], rows=int(w[4])))
            elif w[0] == 'STRUCT':
                kv = dict(t.split('=') for t in w[2:] if '=' in t)
                structs[int(w[1])] = kv
            elif w[0] == 'RECHECK':
                recheck[int(w[1])] = hx(w[2])
    return recs, structs, recheck


def certify(L, rec):
    """Exact interval recursion.  Returns dict with sumAlo, ok, bound, intervals."""
    X = Fraction(rec['xc'])
    B1 = X * (1 + X) / (1 - X)
    Blo, Bhi, theta = {1: B1}, {1: B1}, {}
    for l in range(2, L + 1):
        if l in rec['cert']:
            c = rec['cert'][l]
            th = c['theta']
            check(0 <= th < 1, (L, l, 'theta >= 1'))
            Blo[l] = c['Plo']
            Bhi[l] = c['Phi'] + c['chi'] * th / (1 - th)
            theta[l] = th
        elif l in rec['low']:
            check(l == L, 'only the top span may be lower-only')
            Blo[l], Bhi[l] = rec['low'][l]['Plo'], None
        else:
            raise ValueError(f'L={L}: span {l} missing')
    Alo, Ahi = {}, {}
    for l in range(1, L + 1):
        Alo[l] = Blo[l] - sum(Ahi[l - k] * Bhi[k] for k in range(1, l))
        if Bhi[l] is not None:
            Ahi[l] = Bhi[l] - sum(max(Alo[l - k], 0) * Blo[k] for k in range(1, l))
    s = sum(Alo.values())
    bound = 1 / X
    floor9 = Fraction(math.floor(bound * 10 ** 9), 10 ** 9)
    return dict(X=X, Blo=Blo, Bhi=Bhi, Alo=Alo, Ahi=Ahi, theta=theta, sum=s, ok=s >= 1, bound=bound,
                floor9=floor9)


def dec(q, d=9):
    """floor of a positive Fraction to d decimals, as a string"""
    v = math.floor(q * 10 ** d)
    return f"{v // 10 ** d}.{v % 10 ** d:0{d}d}"


def write_cert(path, L, rec, res, src):
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(f"# Certificate: mu(Z^2) >= 1/x_c from sum_{{l<={L}}} A_l(x_c) >= 1 (Theorem 1, "
                 f"notes/lower-bound-opus.md).\n# Source: {src} (bridges_tm.c output), checked by "
                 f"bridges_post.py in exact rationals.\n")
        if rec.get('beamlow'):
            fh.write(f"# Top span {L}: beam-truncated lower bound from bridges_beam.c ({rec['beamlow']}); "
                     f"admissible by Lemma B (notes/entry-draft-beam.md).\n")
        fh.write(f"x_c = {rec['xc'].hex()} = {res['X'].numerator}/{res['X'].denominator}\n")
        fh.write(f"1/x_c = {res['bound'].numerator}/{res['bound'].denominator} = {dec(res['bound'], 15)}...\n")
        fh.write(f"bound (floor, 9 decimals): mu >= {dec(res['bound'])}\n")
        fh.write(f"sum A_l^lo = {dec(res['sum'], 20)}...  (>= 1: {res['ok']})\n")
        fh.write("# l  B_l^lo (hex)  B_l^hi = P^hi + c^hi th/(1-th): P^hi, c^hi, theta (hex)  rows  "
                 "A_l^lo  A_l^hi (decimal, 18 digits)\n")
        fh.write(f"1  exact x(1+x)/(1-x)  A_1 = B_1 = {dec(res['Alo'][1], 18)}\n")
        for l in range(2, L + 1):
            ahi = dec(res['Ahi'][l], 18) if l in res['Ahi'] else '-'
            if l in rec['cert']:
                c = rec['cert'][l]
                fh.write(f"{l}  {c['lo_hex']}  {c['Phi_hex']} {c['chi_hex']} {c['theta_hex']}  {c['rows']}  "
                         f"{dec(res['Alo'][l], 18)}  {ahi}\n")
            else:
                c = rec['low'][l]
                fh.write(f"{l}  {c['lo_hex']}  (lower only)  {c['rows']}  {dec(res['Alo'][l], 18)}  {ahi}\n")


def compare_proto(recs):
    sys.path.insert(0, HERE)
    import bridges_tm as bt  # noqa: E402  (prototype, needs numpy)
    tms = [None, None]
    worst_lo = worst_hi = 0.0
    ok = True
    for L in sorted(recs):
        if L < 2:
            continue
        while len(tms) <= L:
            tms.append(bt.CellTM(len(tms)))
        rec = recs[L]
        res = certify(L, rec)
        s, Blo, Bhi, Alo, Ahi, info = bt.certify(tms[:L + 1], rec['xc'], rtol=1e-14)
        line = []
        for l in range(2, L + 1):
            clo, chi = res['Blo'][l], res['Bhi'][l]
            plo, phi = Blo[l], Bhi[l]
            dlo = abs(float((clo - plo) / plo))
            worst_lo = max(worst_lo, dlo)
            if chi is not None:
                dhi = abs(float((chi - phi) / phi))
                worst_hi = max(worst_hi, dhi)
                overlap = max(clo, plo) <= min(chi, phi)
                ok &= overlap
                line.append(f"l={l}: dlo={dlo:.1e} dhi={dhi:.1e}{'' if overlap else ' NO OVERLAP'}")
        print(f"  proto L={L}: python sumAlo>=1: {s >= 1};  " + '; '.join(line))
    print(f"COMPARE-PROTO max rel diff of B_l endpoints: lo {worst_lo:.2e}, hi {worst_hi:.2e}; "
          f"all intervals overlap: {ok}")
    return ok and worst_lo < 1e-12 and worst_hi < 1e-12


def cmd_post(args):
    recs, structs, recheck = parse(args.file)
    allok = True
    print(f"# bridges_post.py on {args.file}")
    for l, kv in sorted(structs.items()):
        if l in PROTO_S:
            m = int(kv['S']) == PROTO_S[l] and int(kv['nnz']) == PROTO_NNZ[l]
            allok &= m
            print(f"STRUCT l={l}: S={kv['S']} nnz={kv['nnz']} invalid={kv.get('invalid')}  "
                  f"prototype S={PROTO_S[l]} nnz={PROTO_NNZ[l]}  match={m}")
    for L in sorted(recs):
        res = certify(L, recs[L])
        allok &= res['ok']
        widths = [float((res['Bhi'][l] - res['Blo'][l]) / res['Blo'][l]) for l in res['theta']]
        th = ' '.join(f"{l}:{float(t):.4f}" for l, t in sorted(res['theta'].items()))
        b = dec(res['bound'])
        cmp = ''
        if L in PROTO:
            cmp = f"  prototype {PROTO[L]}  match={b == PROTO[L]}"
        if L >= 15:
            cmp += f"  vs Jensen 2.625622: {'ABOVE' if res['bound'] > JENSEN else 'not above'} by {float(res['bound'] - JENSEN):+.3e}"
        print(f"L={L:2d}  sumAlo={float(res['sum']):.15f} ok={res['ok']}  mu >= {b}{cmp}")
        print(f"       x_c={recs[L]['xc'].hex()}  A_L^lo={float(res['Alo'][L]):.6e}  "
              f"max rel width (l<L certified) {max(widths) if widths else 0:.2e}  theta: {th}")
        for bm in recs[L].get('beam', []):
            ok_hi = res['Bhi'].get(L) is not None and bm['Plo'] <= res['Bhi'][L]
            allok &= ok_hi
            r2 = dict(recs[L])
            r2['cert'] = {l: c for l, c in recs[L]['cert'].items() if l != L}
            r2['low'] = {L: dict(Plo=bm['Plo'], rows=bm['rows'], lo_hex=bm['lo_hex'])}
            res2 = certify(L, r2)
            phi = (res['Alo'][L] - res2['Alo'][L]) / res['Alo'][L]
            print(f"       BEAM K={bm['K']}: B_L^beam <= B_L^hi (exact): {ok_hi};  rel deficit of B_L "
                  f"{float((res['Blo'][L] - bm['Plo']) / res['Blo'][L]):+.3e};  loss of A_L^lo {float(phi):+.3e};  "
                  f"sumAlo-1 {float(res2['sum'] - 1):+.3e}")
        if L in recheck and L in recs[L]['low']:
            a, b2 = recs[L]['low'][L]['Plo'], recheck[L]
            print(f"       RECHECK B_L^lo: {float(a):.17g} vs {float(b2):.17g}, rel diff {float(abs(a - b2) / a):.2e}")
        if args.cert_out:
            path = args.cert_out.replace('{L}', str(L))
            write_cert(path, L, recs[L], res, args.source or args.file)
            print(f"       certificate written to {path}")
    if args.compare_proto:
        allok &= compare_proto(recs)
    print('POST ALL OK' if allok else 'POST FAILURE')
    return 0 if allok else 1


def cmd_series(args):
    sys.path.insert(0, HERE)
    import bridges_tm as bt  # noqa: E402
    ser = {}
    with open(args.file, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            w = line.split()
            if w and w[0] == 'SERIES':
                ser[int(w[1])] = [0] + [int(v) for v in w[2:]]
    lmax = max(ser)
    nmax = len(ser[1]) - 1
    b, a = bt.brute_bridges(nmax, lmax)
    ok = True
    Aser = {}
    for l in range(1, lmax + 1):
        want = [b.get((n, l), 0) for n in range(1, nmax + 1)]
        got = ser[l][1:]
        ok &= got == want
        s = list(ser[l])
        for k in range(1, l):
            for n in range(nmax + 1):
                s[n] -= sum(Aser[l - k][i] * ser[k][n - i] for i in range(n + 1))
        Aser[l] = s
        wa = [a.get((n, l), 0) for n in range(1, nmax + 1)]
        ok &= s[1:] == wa
        print(f"l={l}: b (C) == brute {got == want}; a via (R) == brute {s[1:] == wa}; b={got[:10]}...")
    print(f"SERIES l<={lmax}, n<={nmax}: {'ALL OK' if ok else 'MISMATCH'}")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['post', 'series'])
    ap.add_argument('file')
    ap.add_argument('--cert-out', help="certificate file path; '{L}' is replaced by the span")
    ap.add_argument('--compare-proto', action='store_true')
    ap.add_argument('--source', help='label of the run for the certificate header')
    args = ap.parse_args()
    sys.exit(cmd_post(args) if args.mode == 'post' else cmd_series(args))


if __name__ == '__main__':
    main()
