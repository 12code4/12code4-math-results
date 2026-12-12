"""Compare the CERT lines of the L = 14 run with an independent re-run of the exact spans at the same
x_c (bridges_tri.c --cert LMAX x_c, here with 1 thread instead of the run's 2), and re-certify the
L = 14 sum with the re-run's spans substituted (exact rationals, check_tri14.py).

  python cmp_rerun.py RUNLOG RERUNLOG [RERUNLOG ...]
"""
import os
import struct
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_tri14 import CheckError, certify, hexfrac, need, read_blocks  # noqa: E402


def ulps(a, b):
    ia = struct.unpack('<q', struct.pack('<d', float.fromhex(a)))[0]
    ib = struct.unpack('<q', struct.pack('<d', float.fromhex(b)))[0]
    return ib - ia


def main(argv):
    run = read_blocks(argv[1])[14][0]
    base = certify(run)
    subst = dict(run, cert=dict(run['cert']))
    worst = 0
    for path in argv[2:]:
        bl = read_blocks(path)
        for L, blks in bl.items():
            blk = blks[-1]
            need(blk['xhex'] == run['xhex'], f'{path}: re-run at another x')
            for l, c in sorted(blk['cert'].items()):
                r = run['cert'][l]
                du = [ulps(r[k], c[k]) for k in ('Plo', 'Phi', 'chi', 'theta')]
                worst = max(worst, max(abs(d) for d in du))
                rows_eq = r['rows'] == c['rows']
                # interval of the re-run must overlap the run's interval (both contain B_l(x_c))
                lo1, lo2 = hexfrac(r['Plo']), hexfrac(c['Plo'])
                th1, th2 = hexfrac(r['theta']), hexfrac(c['theta'])
                hi1 = hexfrac(r['Phi']) + hexfrac(r['chi']) * th1 / (1 - th1)
                hi2 = hexfrac(c['Phi']) + hexfrac(c['chi']) * th2 / (1 - th2)
                ov = max(lo1, lo2) <= min(hi1, hi2)
                need(ov and rows_eq, f'span {l}: intervals disjoint or rows differ')
                print(f'span {l:2d}: ulp(rerun - run) Plo {du[0]:+d} Phi {du[1]:+d} chi {du[2]:+d} theta {du[3]:+d}; '
                      f'rows {c["rows"]} equal; intervals overlap: {ov}  ({path.split("/")[-1]})')
                subst['cert'][l] = c
    res = certify(subst)
    print(f'max |ulp| difference: {worst}')
    print(f'L=14 re-certified with the re-run spans substituted: sumAlo-1 = {float(res["sum"] - 1):.6e} '
          f'(run: {float(base["sum"] - 1):.6e}), ok={res["ok"]}, difference {float(res["sum"] - base["sum"]):+.2e}')
    return 0 if res['ok'] else 1


if __name__ == '__main__':
    try:
        sys.exit(main(sys.argv))
    except CheckError as e:
        print(f'CHECK FAILED: {e}')
        sys.exit(1)
