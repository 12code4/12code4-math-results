"""Independent exact checker for the triangular L = 14 beam certificate (referee, machine 3, 2026-11-27).

Written from the definitions in notes/tri-lower-opus.md §1 (Theorem 1, Lemma 1'(a)),
notes/lower-bound-opus.md §1-2 (recursion (R), Lemma 4) and notes/entry-draft-beam.md §1
(Lemma B, Theorem B).  It imports nothing from the lab's post-processors: its own hex-float
parser, its own log parser, its own interval recursion, all in fractions.Fraction.  Every check
raises CheckError (no assert, so python -O changes nothing).

  python check_tri14.py cert LOG [--L 14]        certify the (last) XC block of span L in LOG
  python check_tri14.py all LOG                   certify the last XC block of every L in LOG
  python check_tri14.py compare LOG CERTFILE      certificate file == log numbers, field by field
  python check_tri14.py audit LOG [--K 20000000] [--L 14]  run-log audit (self-tests, closure, STRUCT, beam)

Definitions used (x = x_c, an exact dyadic rational):
  B_1 = 2x(1+x)/(1-x)                                  [Lemma 1'(a): two stubs, column-1 line walks]
  CERT L l Plo Phi chi theta rows:  B_l in [Plo, Phi + chi*theta/(1-theta)], 0 <= theta < 1  [Lemma 4]
  LOW  L L Plo rows (top span only): B_L >= Plo                                   [Lemma B / eval_lo]
  A_l^lo = B_l^lo - sum_{k<l} A_{l-k}^hi B_k^hi            (1 <= l <= L)
  A_l^hi = B_l^hi - sum_{k<l} max(A_{l-k}^lo, 0) B_k^lo    (1 <= l <  L; B_L^hi never used)
  sum_{l<=L} A_l^lo >= 1  =>  mu(tri) >= 1/x               [Theorem 1 / Theorem B]
"""
import re
import sys
from fractions import Fraction

TOPTAB_S = {2: 9, 3: 31, 4: 110, 5: 392, 6: 1399, 7: 5007, 8: 17995, 9: 64991, 10: 235925,
            11: 860741, 12: 3155278, 13: 11617920}          # notes/tri-lower-opus.md §2 table
TOPTAB_NNZ = {2: 60, 3: 349, 4: 1795, 5: 8505, 6: 38205, 7: 165794, 8: 703205, 9: 2936260,
              10: 12125355, 11: 49668881, 12: 202230834, 13: 819599483}


class CheckError(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckError(msg)


HEXRE = re.compile(r'^0x([0-9a-f])(?:\.([0-9a-f]*))?p([+-]?\d+)$')


def hexfrac(s):
    """Exact value of a C99 %a double literal, parsed digit by digit (no float involved)."""
    m = HEXRE.match(s)
    need(m is not None, f'not a hex float: {s}')
    lead, frac, e = m.group(1), m.group(2) or '', int(m.group(3))
    need(lead in '01', f'non-normalised hex float {s}')
    v = Fraction(int(lead + frac, 16), 16 ** len(frac)) * Fraction(2) ** e
    # it must be a double (53-bit significand), and agree with Python's own parser
    need(Fraction(float.fromhex(s)) == v, f'hex float {s} is not an exact double')
    return v


def dec_floor(q, n):
    """floor(q * 10^n) / 10^n as a string with n decimals (q >= 0)."""
    need(q >= 0, 'dec_floor of a negative number')
    i = q.numerator * 10 ** n // q.denominator
    s = str(i).rjust(n + 1, '0')
    return s[:-n] + '.' + s[-n:]


def dec_round(q, n):
    i = (q * 10 ** n + Fraction(1, 2)).__floor__()
    s = str(i).rjust(n + 1, '0')
    return s[:-n] + '.' + s[-n:]


def fields(line):
    return line.split('#')[0].split()


def read_blocks(path):
    """Lines of LOG grouped into XC blocks: blocks[L] = list of blocks (in file order); a block is a
    dict with x (hex string), the CERT/LOW lines (as field lists) that follow it before the next XC."""
    blocks = {}
    cur = None
    with open(path, encoding='utf-8') as fh:
        for raw in fh:
            w = fields(raw)
            if not w:
                continue
            if w[0] == 'XC':
                need(len(w) == 4, f'bad XC line {raw!r}')
                L = int(w[1])
                cur = dict(L=L, xhex=w[2], cert={}, low={}, lowraw={}, lines=[])
                blocks.setdefault(L, []).append(cur)
            elif w[0] in ('CERT', 'LOW'):
                need(cur is not None, f'{w[0]} line before any XC line')
                L, l = int(w[1]), int(w[2])
                need(L == cur['L'], f'{w[0]} line of span problem {L} inside the XC block of {cur["L"]}')
                tab = cur['cert'] if w[0] == 'CERT' else cur['low']
                need(l not in cur['cert'] and l not in cur['low'], f'span {l} given twice in block L={L}')
                if w[0] == 'CERT':
                    need(len(w) == 8, f'bad CERT line {raw!r}')
                    tab[l] = dict(Plo=w[3], Phi=w[4], chi=w[5], theta=w[6], rows=int(w[7]))
                else:
                    need(len(w) == 5, f'bad LOW line {raw!r}')
                    tab[l] = dict(Plo=w[3], rows=int(w[4]))
                    cur['lowraw'][l] = raw.rstrip('\n')
                cur['lines'].append(raw.rstrip('\n'))
    return blocks


def certify(blk):
    """The exact interval recursion of the module docstring, for one XC block."""
    L = blk['L']
    x = hexfrac(blk['xhex'])
    need(0 < x < 1, 'x_c not in (0, 1)')
    one = Fraction(1)
    B1 = 2 * x * (1 + x) / (1 - x)
    Blo, Bhi, info = {1: B1}, {1: B1}, {}
    lowonly = []
    for l in range(2, L + 1):
        if l in blk['cert']:
            c = blk['cert'][l]
            Plo, Phi, chi, th = (hexfrac(c[k]) for k in ('Plo', 'Phi', 'chi', 'theta'))
            need(0 <= th < 1, f'span {l}: theta = {float(th)} not in [0, 1)')
            need(0 < Plo <= Phi, f'span {l}: not 0 < P^lo <= P^hi')
            need(0 <= chi <= Phi, f'span {l}: c^hi not in [0, P^hi]')
            need(c['rows'] >= 2, f'span {l}: fewer than 2 rows')
            Blo[l] = Plo
            Bhi[l] = Phi + chi * th / (one - th)
            info[l] = dict(theta=th, rows=c['rows'], relw=(Bhi[l] - Blo[l]) / Blo[l])
        elif l in blk['low']:
            need(l == L, f'span {l} < L = {L} is lower-only: not admissible (Theorem B)')
            Plo = hexfrac(blk['low'][l]['Plo'])
            need(Plo >= 0, 'negative LOW value')
            Blo[l], Bhi[l] = Plo, None
            lowonly.append(l)
            info[l] = dict(rows=blk['low'][l]['rows'])
        else:
            raise CheckError(f'L = {L}: span {l} missing in the XC block')
    Alo, Ahi = {}, {}
    for l in range(1, L + 1):
        sub = Fraction(0)
        for k in range(1, l):
            need(Bhi[k] is not None and (l - k) in Ahi, 'an upper end of a lower-only span would be used')
            sub += Ahi[l - k] * Bhi[k]
        Alo[l] = Blo[l] - sub
        if l < L or Bhi[L] is not None:
            if Bhi[l] is None:
                raise CheckError(f'span {l} < L lower-only')
            sub = Fraction(0)
            for k in range(1, l):
                sub += max(Alo[l - k], Fraction(0)) * Blo[k]
            Ahi[l] = Bhi[l] - sub
            need(Alo[l] <= Ahi[l], f'span {l}: A^lo > A^hi')
    S = sum(Alo.values())
    return dict(L=L, x=x, B1=B1, Blo=Blo, Bhi=Bhi, Alo=Alo, Ahi=Ahi, sum=S, ok=S >= 1, mu=1 / x,
                info=info, lowonly=lowonly)


def report(res, out=print):
    L, x = res['L'], res['x']
    out(f'L={L}  x_c = {x.numerator}/{x.denominator}  1/x_c = {res["mu"].numerator}/{res["mu"].denominator}')
    out(f'      1/x_c = {dec_floor(res["mu"], 15)}...   floor9: mu(tri) >= {dec_floor(res["mu"], 9)}')
    out(f'      sum A_l^lo = {dec_floor(res["sum"], 20)}...  (>= 1: {res["ok"]});  margin {float(res["sum"] - 1):.6e}')
    out(f'      lower-only spans: {res["lowonly"]}')
    relw = [float(i['relw']) for i in res['info'].values() if 'relw' in i]
    if relw:
        out(f'      max rel width of the two-sided spans: {max(relw):.3e}; theta range '
            f'{min(float(i["theta"]) for i in res["info"].values() if "theta" in i):.4f}..'
            f'{max(float(i["theta"]) for i in res["info"].values() if "theta" in i):.4f}')
    out(f'      A_1 = B_1 = {dec_floor(res["B1"], 18)}  A_L^lo = {float(res["Alo"][L]):.9e}  '
        f'min A_l^lo = {float(min(res["Alo"].values())):.3e}')


def cmd_cert(path, L, verbose=True):
    blocks = read_blocks(path)
    need(L in blocks, f'no XC block for L = {L}')
    res = certify(blocks[L][-1])
    if verbose:
        report(res)
        S = res['sum']
        if res['lowonly'] == [L]:
            Blo = res['Blo'][L]
            # how far the top span could drop and still certify (A_L^lo is linear in B_L^lo, slope 1)
            out = S - 1
            print(f'      top span lower-only: B_L^lo = {float(Blo):.15e}; it may be lower by {float(out):.3e} '
                  f'(relative {float(out / Blo):.3e}) and still certify; without span L the sum is '
                  f'{float(S - res["Alo"][L]):.9f} (< 1: the top span is load-bearing: {S - res["Alo"][L] < 1})')
    return res


def cmd_all(path):
    blocks = read_blocks(path)
    out = {}
    for L in sorted(blocks):
        res = certify(blocks[L][-1])
        out[L] = res
        print(f'L={L:2d}  blocks={len(blocks[L])}  sumAlo-1={float(res["sum"] - 1):+.3e}  ok={res["ok"]}  '
              f'mu(tri) >= {dec_floor(res["mu"], 9)}  lower-only={res["lowonly"]}')
    return out


def cmd_compare(path, certpath, L=14):
    blocks = read_blocks(path)
    need(len(blocks.get(L, [])) == 1, f'expected exactly one XC block for L = {L}')
    blk = blocks[L][0]
    res = certify(blk)
    lines = open(certpath, encoding='utf-8').read().splitlines()
    body = [ln for ln in lines if not ln.startswith('#')]
    n = 0

    def eq(a, b, what):
        nonlocal n
        need(a == b, f'{what}: certificate {a!r} != log/recomputed {b!r}')
        n += 1

    kv = {}
    for ln in body:
        if ' = ' in ln and not ln.split()[0].isdigit():
            k, v = ln.split(' = ', 1)
            kv[k.strip()] = v.strip()
    x = res['x']
    eq(kv['x_c'], f'{blk["xhex"]} = {x.numerator}/{x.denominator}', 'x_c')
    mu = res['mu']
    eq(kv['1/x_c'], f'{mu.numerator}/{mu.denominator} = {dec_floor(mu, 15)}...', '1/x_c')
    bl = [ln for ln in body if ln.startswith('bound')][0]
    eq(bl, f'bound (floor, 9 decimals): mu(tri) >= {dec_floor(mu, 9)}', 'bound line')
    eq(kv['sum A_l^lo'], f'{dec_floor(res["sum"], 20)}...  (>= 1: True)', 'sum line')
    rows = [ln.split() for ln in body if ln.split() and ln.split()[0].isdigit()]
    need([int(r[0]) for r in rows] == list(range(1, L + 1)), 'span rows of the certificate are not 1..L')
    eq(rows[0][-1], dec_floor(res['Alo'][1], 18), 'A_1')
    eq(' '.join(rows[0][1:-1]), 'exact 2x(1+x)/(1-x) A_1 = B_1 =', 'B_1 text')
    for r in rows[1:]:
        l = int(r[0])
        if l < L:
            c = blk['cert'][l]
            eq(r[1:6], [c['Plo'], c['Phi'], c['chi'], c['theta'], str(c['rows'])], f'span {l} hex fields')
            eq(r[6], dec_floor(res['Alo'][l], 18), f'A_{l}^lo')
            eq(r[7], dec_floor(res['Ahi'][l], 18), f'A_{l}^hi')
        else:
            c = blk['low'][l]
            eq(r[1:6], [c['Plo'], '(lower', 'only)', str(c['rows']), dec_floor(res['Alo'][l], 18)], 'top span fields')
            eq(r[6], '-', 'top span A^hi')
    hdr = [ln for ln in lines if ln.startswith('# Top span')]
    need(len(hdr) == 1 and 'K=20000000' in hdr[0], 'top-span beam header line missing or K differs')
    m = re.search(r'BEAM (K=\d+)', blk['lowraw'][L])
    need(m and m.group(1) in hdr[0], 'beam K of the header != K of the LOW line')
    print(f'COMPARE {certpath}: {n} fields equal to the log ({path}) and to this checker; decimals are floors')
    return n


def cmd_audit(path, K=20000000, L=14):
    txt = open(path, encoding='utf-8').read().splitlines()
    notes = []

    def ok(msg):
        notes.append('ok   ' + msg)

    need(not any('FATAL' in t for t in txt), 'FATAL line in the log')
    ok('no FATAL line')
    st = [t for t in txt if t.startswith('# rounding self-test')]
    need(len(st) == 1, 'rounding self-test line missing')
    m = re.search(r'scalar (\w+); kernel: (\d+) strict dn<up, (\d+) order violations', st[0])
    need(m and m.group(1) == 'ok' and int(m.group(2)) > 0 and m.group(3) == '0', 'rounding self-test not passed')
    ok(f'rounding self-test: {st[0][2:]}')
    bt = [t for t in txt if t.startswith('# beam rounding self-test')]
    need(len(bt) == 1 and bt[0].endswith(': ok'), 'beam self-test line missing or failed')
    ok(f'beam self-test: {bt[0][2:]}')
    hdr = [t for t in txt if t.startswith('# bridges_tri.c')]
    ok(f'header: {hdr[0][2:]}')
    bi = [t for t in txt if t.startswith('BEAMINFO')]
    need(len(bi) == 1 and f'L={L} K={K} ' in bi[0], f'BEAMINFO line missing or K != {K}')
    ok(f'beam parameters: {bi[0]}')
    builds = [t for t in txt if t.startswith('# build L=')]
    for t in builds:
        need(re.search(r'closure in \d+ frontier rows', t), f'build line without closure: {t}')
    ok(f'{len(builds)} builds, each "closure in N frontier rows"')
    structs = {}
    for t in txt:
        if t.startswith('STRUCT ') and t.split()[1].isdigit():   # skip the appended post-processor echo
            w = t.split()
            kv = dict(s.split('=') for s in w[2:] if '=' in s)
            structs.setdefault(int(w[1]), []).append(kv)
    for l, kvs in structs.items():
        for kv in kvs:
            need(int(kv['S']) == TOPTAB_S[l] and int(kv['nnz']) == TOPTAB_NNZ[l], f'STRUCT {l} differs from the table')
            need(kv['invalid'] == '0', f'STRUCT {l} invalid != 0')
    if not structs:
        raise CheckError('no STRUCT lines')
    ok(f'STRUCT S and nnz equal to notes/tri-lower-opus.md §2 for l = {sorted(structs)} '
       f'(each {len(next(iter(structs.values())))}x); invalid=0 (computed only for l <= 12)')
    blocks = read_blocks(path)
    need(list(blocks) == [L] and len(blocks[L]) == 1, 'expected exactly one XC block')
    blk = blocks[L][0]
    need(sorted(blk['cert']) == list(range(2, L)) and list(blk['low']) == [L], 'spans of the XC block')
    ok(f'XC block: CERT for l = 2..{L - 1}, LOW only for l = {L}')
    low = blk['lowraw'][L]
    m = re.search(r'BEAM K=(\d+) lo=\S+ maxD=(\d+) maxE=(\d+) pruned=(\d+)', low)
    need(m and int(m.group(1)) == K, 'top LOW line is not a BEAM line with this K')
    ok(f'top span LOW is the beam pass: K={m.group(1)} maxD={m.group(2)} maxE={m.group(3)} pruned={m.group(4)}')
    zl = [t for t in txt if t.startswith('CERT ') and 'zerolo=0' not in t]
    need(not zl, 'CERT line with zerolo != 0')
    ok('every CERT line has zerolo=0 (no upper-pass state with a zero lower value)')
    xt = [t.split() for t in txt if t.startswith('XCTRY')]
    lt = [t for t in txt if t.startswith('LOWTRY')]
    need(len(xt) == len(lt) >= 1, 'XCTRY/LOWTRY mismatch')
    need(xt[-1][2] == blk['xhex'], 'final XC differs from the last XCTRY')
    need(lt[-1].split()[2] == blk['low'][L]['Plo'], 'LOW value differs from the last LOWTRY')
    ok(f'{len(xt)} XC attempt(s); XC = last XCTRY; LOW = last LOWTRY value')
    dual = [t for t in txt if t.startswith('# beam pass') and 'nd=3' in t]
    lowp = [t for t in txt if t.startswith('# beam pass') and 'nd=1' in t]
    need(len(dual) == 1 and len(lowp) == len(xt), 'beam pass summary lines')
    rd = int(re.search(r'rows=(\d+)', dual[0]).group(1))
    rl = int(re.search(r'rows=(\d+)', lowp[-1]).group(1))
    need(rd == rl == blk['low'][L]['rows'], 'rows of dual / lower / LOW differ')
    ok(f'beam dual pass and beam lower pass both {rd} rows = LOW rows')
    cs = [t for t in txt if t.startswith('CSUM')]
    need(len(cs) == 1, 'CSUM line')
    csum = Fraction(re.search(r'sumAlo=(\S+)', cs[0]).group(1))
    res = certify(blk)
    need(csum <= res['sum'], 'C-side directed sum exceeds the exact sum')
    ok(f'C-side CSUM {float(csum):.16f} <= exact {float(res["sum"]):.16f} (directed rounding is conservative)')
    for n_ in notes:
        print(n_)
    print('AUDIT OK')


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    mode, path = argv[1], argv[2]
    try:
        if mode == 'cert':
            L = int(argv[argv.index('--L') + 1]) if '--L' in argv else 14
            res = cmd_cert(path, L)
            print('CERT CHECK OK' if res['ok'] else 'CERT CHECK: sum < 1')
            return 0 if res['ok'] else 1
        if mode == 'all':
            r = cmd_all(path)
            return 0 if all(v['ok'] for v in r.values()) else 1
        if mode == 'compare':
            cmd_compare(path, argv[3])
            return 0
        if mode == 'audit':
            K = int(argv[argv.index('--K') + 1]) if '--K' in argv else 20000000
            L = int(argv[argv.index('--L') + 1]) if '--L' in argv else 14
            cmd_audit(path, K, L)
            return 0
    except CheckError as e:
        print(f'CHECK FAILED: {e}')
        return 1
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv))
