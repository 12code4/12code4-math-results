"""refA: GS(M; r) from the definition (Entry 22, Lemma GS): d in [2, M] that is NOT W'-packable at (r, 2),
i.e. there is no factorisation d = d1*d2 (d_i >= 1) in which every composite piece, sorted decreasingly,
satisfies c_j <= M/(r+j); primes and 1 are free pieces.  Written from the statement; no lab code.
usage: python3 gs_table.py MLO MHI [r]
"""
import sys


def omega_table(N):
    spf = list(range(N + 1))
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
    Om = [0] * (N + 1)
    for n in range(2, N + 1):
        Om[n] = Om[n // spf[n]] + 1
    return Om


def packable2(d, M, r, Om):
    # pieces d1 * d2 = d
    for d1 in range(1, int(d ** 0.5) + 1):
        if d % d1:
            continue
        d2 = d // d1
        comps = sorted([x for x in (d1, d2) if Om[x] >= 2], reverse=True)
        if all((r + j + 1) * c <= M for j, c in enumerate(comps)):
            return True
    return False


def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    r = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    Om = omega_table(hi)
    allG = set()
    for M in range(lo, hi + 1):
        G = [d for d in range(2, M + 1) if not packable2(d, M, r, Om)]
        allG |= set(G)
        print(M, len(G), ' '.join(map(str, G)))
    print('# union', sorted(allG))


if __name__ == '__main__':
    main()
