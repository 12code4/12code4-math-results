"""Erdos #708, lane G8 (machine 2): the relay from n = 7 to n = 8.
notes/g8-scout-m2-claude.md, Theorem RY.  Own code; uses only src/g7f_core.py (packable, UB).

Theorem RY: if every 7-set with max <= X has h <= 9 on every window, then every 8-set A with
max A = M <= X and some h(A, I) >= 12 satisfies A subset GS(M; 9).  This script enumerates, for
every M < 9^2 * 11 = 891 (GS(M; 9) is empty from there on, Lemma GS), every 8-set
A subset GS(M; 9) with max A = M and computes the window-free bound UB(A) (Lemma PB / UBCalc)
with two tables of proved / assumed g values:
   'H7'    : g*(7) = 9  (valid for 7-subsets of A under the hypothesis H7(M));
   'uncond': g*(7) = 10 (Entry 23).
It prints every A with UB >= 12 under 'H7' as a line "R M a1 .. a8" (input for g7f_window 11).
usage: python3 g8_relay_m2_claude.py [--r 9] > out.txt
"""
import sys, time, itertools, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g7f_core import packable, ptuple, UBCalc, TV, GKNOWN

r = 9
if '--r' in sys.argv:
    r = int(sys.argv[sys.argv.index('--r') + 1])
T = r + 2                      # target: h <= r + 2 (11 for r = 9)
lim = r * r * (r + 2)          # GS(M; r) empty for M >= r^2 (r+2)
t0 = time.time()
g_h7 = dict(GKNOWN); g_h7[7] = r
g_un = dict(GKNOWN)
print("# g8_relay_m2_claude r=%d target h<=%d, M < %d; g*(7)=%d (H7) vs %d (uncond)" % (r, T, lim, r, GKNOWN[7]))
tot = 0; totres = 0; totres_un = 0; hist = {}
for M in range(8, lim):
    GS = [d for d in range(2, M + 1) if not packable(ptuple([d]), M, r, 2)]
    if M not in GS or len(GS) < 8:
        continue
    pool = [d for d in GS if d < M]
    U7 = UBCalc(g_h7); Uu = UBCalc(g_un)
    n = res = resu = 0; ubmax = 0
    for S in itertools.combinations(pool, 7):
        A = tuple(S) + (M,)
        n += 1
        ub = U7.ub(A)
        hist[ub] = hist.get(ub, 0) + 1
        ubmax = max(ubmax, ub)
        if ub >= T + 1:
            res += 1
            print("R %d %s ub=%d tv=%d" % (M, " ".join(map(str, A)), ub, TV(A)))
        if Uu.ub(A) >= T + 1:
            resu += 1
    tot += n; totres += res; totres_un += resu
    print("# M %d |GS|=%d sets %d maxUB(H7) %d residue(H7) %d residue(uncond) %d" % (M, len(GS), n, ubmax, res, resu))
    sys.stdout.flush()
print("# total sets %d residue(H7) %d residue(uncond) %d UB-hist(H7) %s time %.1fs" % (tot, totres, totres_un, dict(sorted(hist.items())), time.time() - t0))
