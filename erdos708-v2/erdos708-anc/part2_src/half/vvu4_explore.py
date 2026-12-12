# half, builder 2026-12-04 evening (task 3): [heuristic] what an exact-union count would do to D4P (k <= n+3).
# NOT a certificate: the union constant u(s) below comes from brute force over 4-antichains with max <= 120
# (vvu4_scan.py, results/hall_dec3/half/eve/vvu4_scan_120.txt), not from a proved lemma.
# The count step (a') of the row, k > (1 - rho_j/2) y_V - 9, is replaced by k > u_j y_V - 14 (exact inclusion-exclusion,
# 15 floor terms, each off by < 1), u_j = max(1 - rho_j/2, u_bf(s')) with s' the least 1/20-grid point >= s_{j+1} and
# u_bf used only for s' >= 4.5 (below that the brute force misses large-max sets).  Only the four count uses of rho
# (empty piece, k_lo, the Case 2 top in checkers A's interval and float paths) change; the V-V sums keep rho_j.
# A patched copy of dqp_A.py is written to a temp dir and imported; dqp_A.py itself is untouched.
# usage: vvu4_explore.py D table utable c lo hi ST     (ST = 0: list checker A's failing pieces at n = lo)
import sys, os, tempfile, importlib, time
sys.dont_write_bytecode = True
os.environ['Q'] = '4'
from fractions import Fraction as F
HALF = '/path/to/erdos-708/src/hall_dec3/half'
D, tab, utab, c, lo, hi, st = int(sys.argv[1]), sys.argv[2], sys.argv[3], F(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
src = open(HALF + '/dqp_A.py').read()
subs = [("(1 - cv(rho) / 2) * Ya - KAP", "cv(UOF(sb)) * Ya - KAPU"),
        ("(kmax + KAP) / (1 - cv(rho) / 2)", "(kmax + KAPU) / cv(UOF(sb))"),
        ("(1 - rho / 2) * ell - KAP", "float(UOF(sb)) * ell - KAPU"),
        ("(kmax + KAP) / (1 - rho / 2)", "(kmax + KAPU) / float(UOF(sb))")]
for a, b in subs:
    assert src.count(a) == 1, a; src = src.replace(a, b)
src += '''
KAPU = 14; UBF = {}
def UOF(s):
    from fractions import Fraction as F
    g = F(-((-s.numerator * 20) // s.denominator), 20)
    b = 1 - rho_of(s) / 2
    return max(b, UBF[g]) if (g >= F(9, 2) and g in UBF) else b
'''
td = tempfile.mkdtemp(); open(td + '/dqp_A_u.py', 'w').write(src)
sys.path.insert(0, HALF); sys.path.insert(0, td)
import dqp_A_u as PA
for line in open(utab):
    if line.startswith('#'): continue
    g, u = line.split()[:2]; PA.UBF[F(g)] = F(u) - F(1, 10 ** 5)   # printed to 5 decimals: round down
rho = {}
for line in open(tab):
    if not line.startswith('#'):
        s_, r_ = line.split()[:2]; rho[F(s_)] = F(r_)
PA.H = F(1, D); PA.RHO.clear(); PA.RHO.update(rho)
t0 = time.time(); last = None; n = hi; probes = 0
if st == 0:
    ok, used = PA.check_n(c, lo, detail=True); bad = [j for j, g in used if g is None]
    print('union-count D4P c=%s n=%d: %s; failing pieces %s (s = 4 + j/%d) [heuristic]' % (c, lo, 'PASS' if ok else 'FAIL', bad, D))
    sys.exit()
while n >= lo:
    probes += 1
    if not PA.check_n(c, n)[0]:
        last = n
        for m in range(min(hi, n + st - 1), n, -1):
            probes += 1
            if not PA.check_n(c, m)[0]: last = m; break
        break
    n -= st
print('D4P(k<=n+3, H=1/%d, union count u_bf(max<=120), KAPU=14) checker A c=%s n in [%d, %d] step %d: last failing n (coarse) = %s '
      '[heuristic: u not proved; coarse scan, %d probes]; %.0f s' % (D, c, lo, hi, st, last, probes, time.time() - t0), flush=True)
