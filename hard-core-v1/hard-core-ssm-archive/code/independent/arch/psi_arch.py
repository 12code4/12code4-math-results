#!/usr/bin/env python3
"""Independent checker (2026-12-04): rigorous per-node factors P_d >= 2^40 alpha_{lam,q}(d), d = 1..Dm.
Candidates: P_d = ceil(2^40 * max_{k<=d} xi_q(k) * (1 + delta)), xi_q(k) computed in mpmath (60 digits)
from the stationarity equation (1-t)(1+lam(1-t)^k) = k t.  Each candidate is then PROVED by
../psi_j_iv.py (interval branch and bound, own code from the earlier independent round):
   mode 0 (xi_q(1) = alpha(1)) <= P_1,   mode j (sup Psi^(j) on [0,1]^2) <= P_{j+1}, j = 1..Dm-1.
Since alpha(d) = max(alpha(d-1), sup Psi^(d-1)) (two-value reduction) and P is nondecreasing,
this proves alpha(d) <= P_d / 2^40 for all d <= Dm.
Usage: psi_arch.py lam_num lam_den q_num q_den Dm [delta]"""
import sys, subprocess, os, math
from mpmath import mp, mpf
mp.dps = 60

def xi(lam, q, k):
    a, b = mpf(0), mpf(1)
    for _ in range(220):
        t = (a + b) / 2
        g = (1 - t) * (1 + lam * (1 - t) ** k) - k * t
        if g > 0: a = t
        else: b = t
    t = (a + b) / 2; F = lam * (1 - t) ** k
    return mpf(k) ** (q - 1) * (t * F / (1 + F)) ** (q / 2)

def main():
    ln, ld, qn, qd, Dm = (int(a) for a in sys.argv[1:6])
    delta = mpf(sys.argv[6]) if len(sys.argv) > 6 else mpf('1e-5')
    lam = mpf(ln) / ld; q = mpf(qn) / qd
    xs = [xi(lam, q, k) for k in range(1, Dm + 1)]
    P = []; m = mpf(0)
    for d in range(1, Dm + 1):
        m = max(m, xs[d - 1]); P.append(int(mp.ceil(m * 2 ** 40 * (1 + delta))))
    print(f"lam={ln}/{ld} q={qn}/{qd} delta={delta}: xi(k) =", ' '.join(mp.nstr(x, 12) for x in xs))
    print("candidate P_d:", ' '.join(map(str, P)))
    here = os.path.dirname(os.path.abspath(__file__))
    ok = True
    for j in range(0, Dm):
        r = subprocess.run([sys.executable, os.path.join(here, '..', 'psi_j_iv.py'), str(j), str(ln), str(ld), str(qn), str(qd), str(P[j])],
                           capture_output=True, text=True)
        line = (r.stdout.strip().splitlines() or ['(no output)'])[-1]
        print(f"  mode {j} vs P_{j+1}: {line}")
        if 'PASS' not in line or r.returncode != 0: ok = False
    print("PSI_ARCH", "PASS" if ok else "FAIL", "P =", ','.join(map(str, P)))
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
