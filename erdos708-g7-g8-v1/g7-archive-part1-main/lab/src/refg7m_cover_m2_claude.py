"""refg7m_cover_m2_claude.py -- independent coverage check for Entry 150 (referee, machine 2).

For each M given, reads the stage-1 residue R(M) (lines "R M a1..a7" of `g7f_enum M M --keepS`,
read from a file or stdin; stage 1 itself is the refereed program of Entries 97/102), forms the
distinct products prod A with my own factorisation, and checks for every product p directly
against the K lines of the certificate (the V lines are NOT used):

    exists P0 in {11, 17, 23, inf} and a K line (id, M0, t, core) with
        M0 <= M,  core_{P0}(p) <= core (componentwise),  t + k_{P0}(p) <= 9,

which implies max_I h(A, I) <= 9 by Lemma PD (applied to p = prod A itself, which satisfies (K)
at length M), Lemma LCM and Lemma WL, given that each K line is true.  Prints per M: residue,
distinct products, uncovered, and the P0 used.

usage: python3 refg7m_cover_m2_claude.py CERT.txt M RESIDUEFILE [M RESIDUEFILE ...]
       (RESIDUEFILE '-' = stdin)
"""
import sys, collections
import numpy as np

KP = [2, 3, 5, 7, 11, 13, 17, 19]
T = 9


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def load_K(path):
    rows = []
    for line in open(path):
        if not line.startswith('K '):
            continue
        t = line.split()
        d = {int(t[i]): int(t[i + 1]) for i in range(4, len(t), 2)}
        if any(p not in KP for p in d):
            raise SystemExit('K line with prime outside KP: ' + line)
        rows.append((int(t[2]), int(t[3]), [d.get(p, 0) for p in KP]))
    M0 = np.array([r[0] for r in rows]); tt = np.array([r[1] for r in rows])
    C = np.array([r[2] for r in rows], dtype=np.int16)
    return M0, tt, C


def main():
    cert = sys.argv[1]
    M0, tt, C = load_K(cert)
    args = sys.argv[2:]
    allok = True
    for i in range(0, len(args), 2):
        M = int(args[i]); src = sys.stdin if args[i + 1] == '-' else open(args[i + 1])
        prods = collections.Counter()
        nres = 0
        for line in src:
            if not line.startswith('R '):
                continue
            t = line.split()
            if int(t[1]) != M:
                raise SystemExit('wrong M')
            A = tuple(int(x) for x in t[2:9])
            assert len(set(A)) == 7 and max(A) == M and min(A) >= 2
            f = collections.Counter()
            for a in A:
                f.update(factor(a))
            prods[tuple(sorted(f.items()))] += 1
            nres += 1
        sel = M0 <= M
        Cm, tm = C[sel], tt[sel]
        used = collections.Counter()
        unc = []
        # group products by (P0 strategy) requirement to avoid repeated scans
        need = {}
        for pr in prods:
            need[pr] = None
        cache = {}
        for pr in prods:
            d = dict(pr)
            ok = False
            for P0 in (11, 17, 23, 10 ** 9):
                core = tuple(d.get(p, 0) if p < P0 else 0 for p in KP)
                if any(p >= 23 and p < P0 for p in d):   # core would contain a prime outside KP
                    continue
                k = sum(e for p, e in d.items() if p >= P0)
                key = (core, k)
                if key not in cache:
                    tmax = T - k
                    if tmax < 1 or not any(core):
                        cache[key] = False
                    else:
                        m = (tm <= tmax) & np.all(Cm >= np.array(core, dtype=np.int16), axis=1)
                        cache[key] = bool(m.any())
                if cache[key]:
                    ok = True
                    used[P0] += 1
                    break
            if not ok:
                unc.append(pr)
        print('M %d residue %d distinct %d uncovered %d P0used %s' % (
            M, nres, len(prods), len(unc), dict(sorted(used.items()))), flush=True)
        for pr in unc[:20]:
            print('  UNCOVERED', pr)
        allok &= not unc
    print('verdict', 'ALL COVERED' if allok else 'NOT COVERED')


if __name__ == '__main__':
    main()
