"""Validation driver for bridges_beam.c (notes/entry-draft-beam.md, "Validation").

  python beam_validate.py local EXE OUT.txt     # L = 2..11 on the owner's PC (single thread, < 1 min CPU)

For every L = 2..11, at the certified x_c of results/bridges_cloud.txt (the --bounds run of bridges_tm.c):
  (a) the exact CERT lines of bridges_beam.c (all spans l <= L, two-sided) are byte-identical to the
      bridges_tm.c lines in bridges_cloud.txt (the exact part of the code is unchanged);
  (b) beam with K = 0 (no pruning) and the same number of rows as the exact pass reproduces the exact
      lower end B_L^lo to <= 1e-14 relative, and is <= B_L^hi;
  (c) beam with K < all (K = 0.7, 0.5 x mid-row states) is <= B_L^hi (exact rationals, via
      bridges_post.py), with the loss of A_L reported;
and for L = 8, 11: (d) `--brun L --keep 0` gives the same certified 9-digit bound as `--run L`
(bridges_tm.c's production path) from the same prediction.
"""
import os
import subprocess
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CLOUD = os.path.join(HERE, '..', 'results', 'bridges_cloud.txt')
PROTO = {1: '2.414213562', 2: '2.517367275', 3: '2.558357607', 4: '2.579607528', 5: '2.592451078',
         6: '2.600986905', 7: '2.607035935', 8: '2.611526247', 9: '2.614978826', 10: '2.617707854',
         11: '2.619913584'}
PROTO_S = {2: 7, 3: 17, 4: 42, 5: 106, 6: 272, 7: 708, 8: 1865, 9: 4963, 10: 13323, 11: 36037}


def cloud_blocks():
    """first successful (CSUM ok=1) XC block of the --bounds run for each L <= 11: x hex, CERT lines"""
    out, cur = {}, None
    with open(CLOUD, encoding='utf-8') as fh:
        for line in fh:
            w = line.split()
            if not w:
                continue
            if w[0] == 'XC':
                cur = (int(w[1]), w[2], [])
            elif w[0] == 'CERT' and cur:
                cur[2].append(' '.join(line.split('#')[0].split()))
            elif w[0] == 'CSUM' and cur:
                L = int(w[1])
                if 'ok=1' in line and L <= 11 and L not in out:
                    out[L] = (cur[1], cur[2])
                cur = None
    return out


def run(exe, args):
    r = subprocess.run([exe, '--threads', '1'] + args, capture_output=True, text=True, timeout=60)
    if r.returncode:
        raise RuntimeError(r.stdout + r.stderr)
    return r.stdout


def main():
    _, mode, exe, outp = sys.argv
    assert mode == 'local'
    blocks = cloud_blocks()
    ok = True
    log = []
    for L in range(2, 12):
        xh, cert_ref = blocks[L]
        rows = int(cert_ref[-1].split()[7])
        mid = 2 * PROTO_S[L]
        Ks = [0] + [int(f * mid) for f in (0.7, 0.5)]
        o = run(exe, ['--brows', str(rows), '--bcert', str(L), xh, '--keep', ','.join(map(str, Ks))])
        log.append(o)
        mine = [' '.join(ln.split('#')[0].split()) for ln in o.splitlines() if ln.startswith('CERT ')]
        a = mine == cert_ref
        lo = Fraction(float.fromhex(cert_ref[-1].split()[3]))
        b0 = [ln for ln in o.splitlines() if ln.startswith('BEAMLOW') and ln.split()[2] == '0'][0].split()
        v0 = Fraction(float.fromhex(b0[3]))
        rel = abs(float((v0 - lo) / lo))
        b = rel <= 1e-14 and int(b0[4]) == rows
        ok &= a and b
        print(f"L={L:2d} x={xh}  (a) CERT lines identical to bridges_tm.c: {a}  "
              f"(b) K=0 vs exact lo: rel {rel:.1e}, rows {b0[4]}/{rows}: {b}")
    for L, pred in ((8, '2.6115'), (11, '2.6199')):
        o1 = run(exe, ['--run', str(L), '--pred', pred])
        o2 = run(exe, ['--brun', str(L), '--pred', pred, '--keep', '0'])
        log += [o1, o2]
        g = lambda o, k: [ln for ln in o.splitlines() if ln.startswith(k)]
        x1, x2 = g(o1, 'XC')[0].split()[2], g(o2, 'XC')[0].split()[2]
        c1, c2 = g(o1, 'CERTIFIED')[0], g(o2, 'CERTIFIED')[0]
        m1 = c1.split('mu>=')[1].split()[0]
        m2 = c2.split('mu>=')[1].split()[0]
        lo1 = Fraction(float.fromhex(g(o1, 'LOW')[0].split()[3]))
        lo2 = Fraction(float.fromhex(g(o2, 'LOW')[0].split()[3]))
        d = m1 == m2 and 'ok=1' in c1 and 'ok=1' in c2
        ok &= d
        print(f"L={L:2d} (d) --run x_c={x1} mu>={m1}; --brun K=0 x_c={x2} mu>={m2}; same bound: {d}; "
              f"B_L lo rel diff {float(abs(lo1 - lo2) / lo1):.1e}")
    with open(outp, 'w', encoding='utf-8') as fh:
        fh.write(''.join(log))
    print('BEAM LOCAL VALIDATION', 'ALL OK' if ok else 'FAILURE')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
