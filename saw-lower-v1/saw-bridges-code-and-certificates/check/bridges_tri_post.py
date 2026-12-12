"""Exact-rational post-processing for src/bridges_tri.c (triangular lattice; notes/tri-lower-opus.md).

Same protocol as bridges_post.py (Z^2), with B_1 = 2x(1+x)/(1-x) (two stubs):
  * B_l from CERT lines: [P^lo, P^hi + c^hi theta/(1-theta)] (Lemma 4), exact dyadic rationals;
  * B_L from a LOW line: lower end only (the top span is needed only from below); the LOW line may
    come from the BEAM section of bridges_tri.c (comment 'BEAM K=...'): a beam-truncated lower bound
    of B_L, admissible by Lemma B of notes/entry-draft-beam.md (refereed in SAW Entry 30).  Exactly
    one span, the top one, may be lower-only (asserted);
  * BEAMLOW lines (bridges_tri.c --bcert): beam lower bounds of the top span at the same x as an exact
    two-sided CERT of that span; checked: beam <= exact upper end (exact rationals); the loss of A_L
    and the Kesten sum with the beamed top span are reported;
  * interval recursion (R) in Fractions; sum_{l<=L} A_l^lo >= 1  =>  mu(tri) >= 1/x_c.

Usage:
  python bridges_tri_post.py post OUT.txt [--cert-out FILE] [--compare-proto] [--proto-max 9]
  python bridges_tri_post.py series OUT.txt   # C series vs C brute force vs Python brute force
  python bridges_tri_post.py calib CERTLOG.txt BEAMPASS.txt [--L 13] [--dF F']
      # beam calibration: the spans l < L of an existing run log at x_c, with the top span replaced by
      # each BEAMPASS value of bridges_tri.c --bpass at the same x_c (deficit, loss of A_L, margin)
"""
import argparse
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bridges_post import dec, parse  # noqa: E402


def check(cond, info):
    """Explicit certificate check: unlike assert, not stripped by python -O."""
    if not cond:
        raise ValueError(f'certificate check failed: {info!r}')

# results/bridges_tri_prototype_pc.txt (certified with the Python prototype bridges_tri.py)
PROTO = {1: '3.561552812', 2: '3.878966169', 3: '3.980194246', 4: '4.029110137', 5: '4.057549746',
         6: '4.075969911', 7: '4.088781310', 8: '4.098155542'}
PROTO_S = {2: 9, 3: 31, 4: 110, 5: 392, 6: 1399, 7: 5007, 8: 17995}
PROTO_NNZ = {2: 60, 3: 349, 4: 1795, 5: 8505, 6: 38205, 7: 165794, 8: 703205}
JENSEN = Fraction('4.118935')


def certify(L, rec):
    X = Fraction(rec['xc'])
    B1 = 2 * X * (1 + X) / (1 - X)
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
    return dict(X=X, Blo=Blo, Bhi=Bhi, Alo=Alo, Ahi=Ahi, theta=theta, sum=s, ok=s >= 1, bound=1 / X)


def write_cert(path, L, rec, res, src):
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(f"# Certificate: mu(triangular) >= 1/x_c from sum_{{l<={L}}} A_l(x_c) >= 1 (Theorem 1, "
                 f"notes/tri-lower-opus.md §1).\n# Source: {src} (bridges_tri.c output), checked by "
                 f"bridges_tri_post.py in exact rationals.  B_1 = 2x(1+x)/(1-x).\n")
        if rec.get('beamlow'):
            fh.write(f"# Top span {L}: beam-truncated lower bound from the BEAM section of bridges_tri.c "
                     f"({rec['beamlow']}); admissible by Lemma B (notes/entry-draft-beam.md, SAW Entry 30).\n")
        fh.write(f"x_c = {rec['xc'].hex()} = {res['X'].numerator}/{res['X'].denominator}\n")
        fh.write(f"1/x_c = {res['bound'].numerator}/{res['bound'].denominator} = {dec(res['bound'], 15)}...\n")
        fh.write(f"bound (floor, 9 decimals): mu(tri) >= {dec(res['bound'])}\n")
        fh.write(f"sum A_l^lo = {dec(res['sum'], 20)}...  (>= 1: {res['ok']})\n")
        fh.write("# l  B_l^lo (hex)  B_l^hi = P^hi + c^hi th/(1-th): P^hi, c^hi, theta (hex)  rows  "
                 "A_l^lo  A_l^hi (decimal, 18 digits)\n")
        fh.write(f"1  exact 2x(1+x)/(1-x)  A_1 = B_1 = {dec(res['Alo'][1], 18)}\n")
        for l in range(2, L + 1):
            ahi = dec(res['Ahi'][l], 18) if l in res['Ahi'] else '-'
            if l in rec['cert']:
                c = rec['cert'][l]
                fh.write(f"{l}  {c['lo_hex']}  {c['Phi_hex']} {c['chi_hex']} {c['theta_hex']}  {c['rows']}  "
                         f"{dec(res['Alo'][l], 18)}  {ahi}\n")
            else:
                c = rec['low'][l]
                fh.write(f"{l}  {c['lo_hex']}  (lower only)  {c['rows']}  {dec(res['Alo'][l], 18)}  {ahi}\n")


def compare_proto(recs, lmax):
    import bridges_tri as bt  # noqa: E402  (prototype, needs numpy)
    tms = [None, None]
    worst_lo = worst_hi = 0.0
    ok = True
    for L in sorted(recs):
        if L < 2 or L > lmax:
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
        print(f"  proto L={L}: python sumAlo>=1: {s >= 1};  " + '; '.join(line), flush=True)
    print(f"COMPARE-PROTO (L<={lmax}) max rel diff of B_l endpoints: lo {worst_lo:.2e}, hi {worst_hi:.2e}; "
          f"all intervals overlap: {ok}")
    # The prototype's a-priori gamma_k inflation uses the largest in-degree of a stage, which here is
    # the virtual completion node (hundreds to thousands of sources), so its intervals are much wider
    # than the C's directed-rounding ones and the endpoint differences above measure that width.
    # Sharper test: the prototype's plain float value must lie within C-interval +- 1e-14 relative.
    worst_f = 0.0
    for L in sorted(recs):
        if L < 2 or L > lmax:
            continue
        res = certify(L, recs[L])
        for l in range(2, L + 1):
            if res['Bhi'][l] is None:
                continue
            v = tms[l].evaluate(recs[L]['xc'], rigorous=False, rtol=1e-16)[0]
            lo, hi = float(res['Blo'][l]), float(res['Bhi'][l])
            d = max(lo - v, v - hi, 0.0) / v
            worst_f = max(worst_f, d)
    print(f"COMPARE-FLOAT (L<={lmax}) prototype float B_l(x_c) outside the C interval by at most {worst_f:.2e} relative")
    return ok and worst_f < 1e-14


def cmd_post(args):
    recs, structs, recheck = parse(args.file)
    allok = True
    print(f"# bridges_tri_post.py on {args.file}")
    for l, kv in sorted(structs.items()):
        if l in PROTO_S:
            m = int(kv['S']) == PROTO_S[l] and int(kv['nnz']) == PROTO_NNZ[l]
            allok &= m
            print(f"STRUCT l={l}: S={kv['S']} nnz={kv['nnz']} invalid={kv.get('invalid')}  "
                  f"prototype S={PROTO_S[l]} nnz={PROTO_NNZ[l]}  match={m}")
        if kv.get('invalid') not in (None, '0'):
            allok = False
            print(f"STRUCT l={l}: invalid states {kv['invalid']}")
    for L in sorted(recs):
        res = certify(L, recs[L])
        allok &= res['ok']
        widths = [float((res['Bhi'][l] - res['Blo'][l]) / res['Blo'][l]) for l in res['theta']]
        th = ' '.join(f"{l}:{float(t):.4f}" for l, t in sorted(res['theta'].items()))
        b = dec(res['bound'])
        cmp = ''
        if L in PROTO:
            cmp = f"  prototype {PROTO[L]}  match={b == PROTO[L]}"
            allok &= b == PROTO[L]
        cmp += f"  vs Jensen 4.118935: {'ABOVE' if res['bound'] > JENSEN else 'below'} by {float(res['bound'] - JENSEN):+.3e}"
        print(f"L={L:2d}  sumAlo={float(res['sum']):.15f} ok={res['ok']}  mu(tri) >= {b}{cmp}")
        print(f"       x_c={recs[L]['xc'].hex()}  A_L^lo={float(res['Alo'][L]):.6e}  "
              f"max rel width (certified spans) {max(widths) if widths else 0:.2e}  theta: {th}")
        lowonly = [l for l in range(2, L + 1) if res['Bhi'][l] is None]
        check(lowonly in ([], [L]), (L, lowonly))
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
        allok &= compare_proto(recs, args.proto_max)
    print('POST ALL OK' if allok else 'POST FAILURE')
    return 0 if allok else 1


def cmd_series(args):
    ser, bru, brua = {}, {}, {}
    with open(args.file, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            w = line.split()
            if len(w) > 2 and w[0] in ('SERIES', 'BRUTE', 'BRUTEA'):
                {'SERIES': ser, 'BRUTE': bru, 'BRUTEA': brua}[w[0]][int(w[1])] = [0] + [int(v) for v in w[2:]]
    lmax = max(ser)
    nmax = len(ser[1]) - 1
    ok = set(ser) == set(bru) == set(brua)
    Aser = {}
    for l in range(1, lmax + 1):
        s = list(ser[l])
        for k in range(1, l):
            for n in range(nmax + 1):
                s[n] -= sum(Aser[l - k][i] * ser[k][n - i] for i in range(n + 1))
        Aser[l] = s
        e1, e2 = ser[l] == bru[l], s == brua[l]
        ok &= e1 and e2
        print(f"l={l}: b (TM) == b (C DFS) {e1}; a via (R) == a (C DFS, definition) {e2}; b={ser[l][1:9]}...")
    # the C brute force itself against the Python brute force (small n)
    import bridges_tri as bt  # noqa: E402
    npy = min(nmax, args.py_nmax)
    b, a = bt.brute_bridges(npy, lmax)
    e3 = all(bru[l][1:npy + 1] == [b.get((n, l), 0) for n in range(1, npy + 1)] and
             brua[l][1:npy + 1] == [a.get((n, l), 0) for n in range(1, npy + 1)] for l in range(1, lmax + 1))
    ok &= e3
    print(f"C DFS == Python DFS (l<={lmax}, n<={npy}): {e3}")
    print(f"SERIES l<={lmax}, n<={nmax}: {'ALL OK' if ok else 'MISMATCH'}")
    return 0 if ok else 1


def cmd_calib(args):
    """Top span of an existing log replaced by beam values at the same x (exact rationals).  The
    'mu est' column is a first-order estimate [heuristic]: 1/x' with x' = x_c - (sumAlo - 1)/F'(x_c)
    (F is decreasing in 1/x, i.e. F' = dF/dx > 0), F' = the NEWTON F' of the log (--dF)."""
    from bridges_post import hx
    recs, _, _ = parse(args.file)
    L = args.L
    rec = recs[L]
    res = certify(L, rec)
    blo = res['Blo'][L]
    print(f"# calib L={L}: spans l<{L} and the exact LOW of span {L} from {args.file}; beam values from {args.beam}")
    print(f"# exact: B_L^lo={float(blo):.15e}  A_L^lo={float(res['Alo'][L]):.6e}  sumAlo-1={float(res['sum'] - 1):+.6e}  "
          f"mu >= {dec(res['bound'])}")
    xb = None
    ok = True
    with open(args.beam, encoding='utf-8') as fh:
        for line in fh:
            w = line.split('#')[0].split()
            if len(w) >= 3 and w[0] == 'XB':
                xb = float.fromhex(w[2])
            if len(w) < 5 or w[0] != 'BEAMPASS' or int(w[1]) != L:
                continue
            check(xb == rec['xc'], 'beam pass at another x')
            K, Pb, rows = int(w[2]), hx(w[3]), int(w[4])
            r2 = dict(rec)
            r2['low'] = {L: dict(Plo=Pb, rows=rows, lo_hex=w[3])}
            r2['cert'] = {l: c for l, c in rec['cert'].items() if l != L}
            res2 = certify(L, r2)
            loss = (res['Alo'][L] - res2['Alo'][L]) / res['Alo'][L]
            est = 1 / (Fraction(rec['xc']) - (res2['sum'] - 1) / Fraction(args.dF))
            ok &= Pb <= blo * (1 + Fraction(1, 10 ** 12))   # beam (any K) <= exact lower pass (+ rounding slack)
            extra = line.split('#')[1].strip() if '#' in line else ''
            print(f"K={K:>10d} rows={rows}  rel deficit of B_L {float((blo - Pb) / blo):+.3e}  loss of A_L^lo "
                  f"{float(loss):+.3e}  sumAlo-1 {float(res2['sum'] - 1):+.3e}  certifies at x_c: {res2['ok']}  "
                  f"mu est {float(est):.9f} [heuristic]  ({extra})")
    print('CALIB OK' if ok else 'CALIB: a beam value exceeds the exact lower pass')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['post', 'series', 'calib'])
    ap.add_argument('file')
    ap.add_argument('beam', nargs='?')
    ap.add_argument('--L', type=int, default=13)
    ap.add_argument('--dF', type=float, default=23.16593)
    ap.add_argument('--cert-out')
    ap.add_argument('--compare-proto', action='store_true')
    ap.add_argument('--proto-max', type=int, default=9)
    ap.add_argument('--py-nmax', type=int, default=11)
    ap.add_argument('--source')
    args = ap.parse_args()
    sys.exit({'post': cmd_post, 'series': cmd_series, 'calib': cmd_calib}[args.mode](args))


if __name__ == '__main__':
    main()
