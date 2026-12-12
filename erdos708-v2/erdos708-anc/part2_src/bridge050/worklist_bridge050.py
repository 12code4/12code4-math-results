# Bridge work list for the n^2/2 strip: every (n, M) with n^2/2 <= M < 0.55 n^2, nlo <= n <= nhi, M NOT in GS(M; 2n-2),
# with mask bit k set iff M < thr_k(n) from thr050.tsv (bits 1 X6, 2 XV, 4 D1, 8 D2c, 16 D2n, 32 CNT).
# Option --ov: CNT threshold = min(thr050 CNT, lever050 cntlev threshold) for 400 <= n <= 596 (Lemma OV / row D4P-VVu-S).
# Feasibility test as worklist_bridge.py: M < (2n-1)^2 so M in GS(M;2n-2) <=> LPF(M) <= 2n-2 and Omega(M) >= 3.
# Self-checks: the feasible complement with nonzero mask must equal work050.tsv exactly (and, with --ov, work050L).
# usage: worklist_bridge050.py thr050.tsv cntlev.tsv work050.tsv work050L.tsv out_noov.tsv out_ov.tsv nlo nhi
import sys, numpy as np
thrf, levf, w050, w050L, out0, out1, nlo, nhi = sys.argv[1:9]
nlo, nhi = int(nlo), int(nhi)
def cl(a, b, n): return -(-a * n * n // b)
TH = {}
for l in open(thrf):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t'); n = int(f[0])
    TH[n] = (int(f[1]), int(f[2]), [int(x) for x in f[5].split()])
LEV = {}
for l in open(levf):
    f = l.rstrip('\n').split('\t'); LEV[int(f[0])] = int(f[1])
N = cl(11, 20, 596) + 10
GPF = np.zeros(N + 1, np.int64); OM = np.zeros(N + 1, np.int64)   # largest prime factor P+(M), Omega(M)
for x in range(2, N + 1):
    if GPF[x] == 0:                                  # x prime (no smaller prime divides it)
        GPF[x::x] = x                                # primes in increasing order: last write = largest prime factor
        y = x
        while y <= N: OM[y::y] += 1; y *= x
feas_lines = []; feasL_lines = []
st = {'noov': 0, 'ov': 0, 'infeas': 0, 'feas': 0}
per_n = []
with open(out0, 'w') as f0, open(out1, 'w') as f1:
    for n in range(15, 597):
        Mlo, Mhi, th = TH[n]
        assert Mlo == cl(1, 2, n) and Mhi == cl(11, 20, n) - 1 and Mhi < (2 * n - 1) ** 2
        r = 2 * n - 2
        Ms = np.arange(Mlo, Mhi + 1)
        feas = (GPF[Mlo:Mhi + 1] <= r) & (OM[Mlo:Mhi + 1] >= 3)
        mask = np.zeros(len(Ms), np.int64)
        for i in range(6): mask |= (Ms < th[i]).astype(np.int64) << i
        cnt_ov = min(th[5], LEV.get(n, 10 ** 18))
        maskL = mask.copy(); maskL[Ms >= cnt_ov] &= ~32
        st['feas'] += int(feas.sum())
        for M, k in zip(Ms[feas & (mask > 0)].tolist(), mask[feas & (mask > 0)].tolist()): feas_lines.append('%d\t%d\t%d\n' % (n, M, k))
        for M, k in zip(Ms[feas & (maskL > 0)].tolist(), maskL[feas & (maskL > 0)].tolist()): feasL_lines.append('%d\t%d\t%d\n' % (n, M, k))
        if nlo <= n <= nhi:
            inf = ~feas; st['infeas'] += int(inf.sum())
            k0 = inf & (mask > 0); k1 = inf & (maskL > 0)
            f0.write(''.join('%d\t%d\t%d\n' % (n, M, k) for M, k in zip(Ms[k0].tolist(), mask[k0].tolist())))
            f1.write(''.join('%d\t%d\t%d\n' % (n, M, k) for M, k in zip(Ms[k1].tolist(), maskL[k1].tolist())))
            st['noov'] += int(k0.sum()); st['ov'] += int(k1.sum())
            per_n.append((n, Mhi - Mlo + 1, int(feas.sum()), int(inf.sum()), int(k0.sum()), int(k1.sum()),
                          int((mask[k0] == 32).sum())))
w = open(w050).read().splitlines(True); wL = open(w050L).read().splitlines(True)
print('feasible points n 15..596:', st['feas'], '(paper: 1,400,304)')
print('feasible complement == work050:', feas_lines == w, len(feas_lines), len(w))
print('feasible complement with OV == work050L:', feasL_lines == wL, len(feasL_lines), len(wL))
print('n %d..%d: infeasible M %d; listed without OV %d; listed with OV %d' % (nlo, nhi, st['infeas'], st['noov'], st['ov']))
with open(out0 + '.per_n', 'w') as g:
    g.write('# n  strip_size feasible infeasible listed_noOV listed_OV listed_noOV_mask32only\n')
    for t in per_n: g.write('\t'.join(map(str, t)) + '\n')
