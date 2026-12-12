"""refg7m_pool_m2_claude.py -- referee R29 (Entry 161), machine 2. Own code.
Writes the input of refg7m_enum_m2_claude for one M: the pool of A(M) (definition and the exhaustive
W'-packability test are those of refg7m_front_m2_claude.py, own code from the Entry 150 review) with the
fine vector of each element at P_F = 23: exponents at 2,3,5,7,11,13,17,19 and k_23 (number of prime
factors >= 23, with multiplicity); flag low = [7d <= M]; last line = fine vector of M.
usage: python3 refg7m_pool_m2_claude.py M > enum.in     (pool size and pool go to stderr)
"""
import sys, collections
from refg7m_front_m2_claude import factor, isprime, packable

SMALL = [2, 3, 5, 7, 11, 13, 17, 19]


def fine(n):
    f = collections.Counter(factor(n))
    return [f.get(p, 0) for p in SMALL] + [sum(e for p, e in f.items() if p >= 23)]


def main():
    M = int(sys.argv[1])
    pool = [d for d in range(2, M) if 9 * d > M and not isprime(d)
            and not packable(factor(d) + factor(M), M, 6, 3)]
    sys.stderr.write('M %d pool %d %s\n' % (M, len(pool), pool))
    print(9, len(pool))
    for d in pool:
        print(int(7 * d <= M), ' '.join(map(str, fine(d))))
    print(' '.join(map(str, fine(M))))


if __name__ == '__main__':
    main()
