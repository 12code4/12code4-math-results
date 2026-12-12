"""Compare beam lower bounds with exact brackets (beam referee, Claude, 2026-11-26).

Inputs (from referee_beam_run.sh and referee_beam_indep.py):
  RUNDIR/bt_cert_L{L}.txt   bridges_tm.c --cert L x     (two-sided CERT lines, all spans <= L)
  RUNDIR/bb_bcert_L{L}.txt  bridges_beam.c --bcert L x  (same CERT lines + BEAMLOW per K)
  INDEP files               BRACKET l ... lo=p/q hi=p/q (own independent transfer matrix)
Checks, all in exact rationals:
  (1) every CERT line of bb is byte-identical to bt's (the exact part of bridges_beam.c);
  (2) beam <= bt's upper end P^hi + c^hi th/(1-th), for every K;
  (3) beam <= own independent upper end, for every K (l <= 12 where available);
  (4) the own bracket overlaps bt's bracket.
Usage: python3 referee_beam_cmp.py RUNDIR LMAX INDEP1 [INDEP2 ...]
"""
import sys
from fractions import Fraction as Q


def H(s):
    return Q(float.fromhex(s))


def cert_lines(path):
    out = {}
    for line in open(path):
        if line.startswith('CERT '):
            w = line.split('#')[0].split()
            out[int(w[2])] = (' '.join(w), w)
    return out


def main():
    rundir, lmax = sys.argv[1], int(sys.argv[2])
    indep = {}
    for p in sys.argv[3:]:
        for line in open(p):
            if line.startswith('BRACKET'):
                w = line.split('#')[0].split()
                l = int(w[1])
                lo = Q(w[4].split('=')[1])
                hi = Q(w[5].split('=')[1])
                indep[l] = (lo, hi)
    allok = True
    print("L  K        rows  beam/exact_lo-1   beam<=bt_hi  beam<=indep_hi")
    for L in range(2, lmax + 1):
        bt = cert_lines(f"{rundir}/bt_cert_L{L}.txt")
        bb = cert_lines(f"{rundir}/bb_bcert_L{L}.txt")
        ident = set(bt) == set(bb) and all(bt[l][0] == bb[l][0] for l in bt)
        allok &= ident
        w = bt[L][1]
        lo, phi, chi, th = H(w[3]), H(w[4]), H(w[5]), H(w[6])
        hi = phi + chi * th / (1 - th)
        ov = ''
        if L in indep:
            ilo, ihi = indep[L]
            o = max(lo, ilo) <= min(hi, ihi)
            allok &= o
            ov = f"own bracket overlaps bt bracket: {o} (own width {float((ihi - ilo) / ilo):.1e}, bt width {float((hi - lo) / lo):.1e})"
        print(f"L={L}: bb CERT lines byte-identical to bt: {ident}; {ov}")
        for line in open(f"{rundir}/bb_bcert_L{L}.txt"):
            if not line.startswith('BEAMLOW'):
                continue
            v = line.split('#')[0].split()
            K, b, rows = int(v[2]), H(v[3]), int(v[4])
            ok1 = b <= hi
            ok2 = b <= indep[L][1] if L in indep else None
            allok &= ok1 and (ok2 is not False)
            print(f"{L:2d} {K:8d} {rows:5d}  {float(b / lo - 1):+.3e}        {ok1}         {ok2}")
    print('CMP ALL OK' if allok else 'CMP FAILURE')


if __name__ == '__main__':
    main()
