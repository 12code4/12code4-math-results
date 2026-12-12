"""refg7m_f3cover_test_m2_claude.py -- referee R35, machine 2. Own code.
Unit test of the absorption search of refg7m_f3cover_m2_claude.c (--test mode) against a brute force written
differently: every assignment of the prime factors of delta (with multiplicity) to the large-prime units (each
unit a copy of a prime in [P0, 23), multiplicity c_p), units with m = 1 dropped, then EVERY order of the remaining
units checked for (t + j) p_j m_j <= M.  Random cases with a fixed seed.
usage: python3 refg7m_f3cover_test_m2_claude.py BINARY [NCASES]
"""
import sys, random, itertools, subprocess

SMALL = [2, 3, 5, 7, 11, 13, 17, 19]
LEV = [11, 13, 17, 19, 23]
LIX = [4, 5, 6, 7, 8]


def brute(M, L, t, cnt, dl):
    units = []
    for i, p in enumerate([11, 13, 17, 19]):
        if p >= LEV[L]:
            units += [p] * cnt[i]
    fac = []
    for i in range(LIX[L]):
        fac += [SMALL[i]] * dl[i]
    if not fac:
        return 1
    if not units:
        return 0
    for asg in itertools.product(range(len(units)), repeat=len(fac)):
        m = [1] * len(units)
        for q, u in zip(fac, asg):
            m[u] *= q
        used = [(units[u], m[u]) for u in range(len(units)) if m[u] > 1]
        for perm in itertools.permutations(used):
            if all((t + j) * p * mm <= M for j, (p, mm) in enumerate(perm, 1)):
                return 1
    return 0


def main():
    binary = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    rnd = random.Random(35)
    cases = []
    while len(cases) < n:
        M = rnd.randint(99, 124)
        L = rnd.randint(0, 3)
        t = rnd.choice([0, 0, 1, 1, 2, 3, 4])
        cnt = [rnd.choice([0, 1, 1, 2, 3]) for _ in range(4)]
        dl = [0] * 8
        lim = [4, 3, 2, 1, 1, 1, 1, 1]
        for i in range(LIX[L]):
            dl[i] = rnd.randint(0, lim[i]) if rnd.random() < 0.6 else 0
        if sum(dl) > 5 or sum(cnt) > 4:
            continue
        cases.append((M, L, t, cnt, dl))
    inp = ''.join('%d %d %d %s %s\n' % (M, L, t, ' '.join(map(str, c)), ' '.join(map(str, d)))
                  for M, L, t, c, d in cases)
    out = subprocess.run([binary, '--test'], input=inp, stdout=subprocess.PIPE, text=True, check=True).stdout.split()
    assert len(out) == len(cases)
    bad = 0
    pos = 0
    for cs, o in zip(cases, out):
        b = brute(*cs)
        pos += b
        if b != int(o):
            bad += 1
            print('MISMATCH', cs, 'C', o, 'brute', b)
    print('cases %d absorbable %d mismatches %d' % (len(cases), pos, bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
