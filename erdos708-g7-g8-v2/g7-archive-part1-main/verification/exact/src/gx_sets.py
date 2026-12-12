"""Task 4: GS(M; 9) from the definition of W'-packable at (u, k) = (9, 2), and
the 8-sets A subset GS(M;9) with max A = M.

d is W'-packable at (u,k) iff its prime multiset splits into m single primes and
the rest into at most s = k - m nonempty groups, the groups assigned to DISTINCT
capacities among floor(M/(u+1)), ..., floor(M/(u+s)), each group product <= its
capacity.  Implemented by brute force over all multiset partitions (no shortcut),
so it is a direct transcription of the definition.

usage: python3 gx_sets.py MMAX outdir
"""
import sys, os
from itertools import combinations, product


def pf(n):
    out = []
    q = 2
    while q * q <= n:
        while n % q == 0:
            out.append(q)
            n //= q
        q += 1
    if n > 1:
        out.append(n)
    return out


def set_partitions(items):
    """all partitions of a list (by index) into nonempty blocks"""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in set_partitions(rest):
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]
        yield [[first]] + part


def packable(d, M, u=9, k=2):
    fs = pf(d)
    n = len(fs)
    idx = list(range(n))
    for m in range(0, k + 1):
        s = k - m
        caps = [M // (u + t) for t in range(1, s + 1)]
        for singles in combinations(idx, m):
            rest = [i for i in idx if i not in singles]
            if not rest:
                return True
            if s == 0:
                continue
            # label each remaining prime with a capacity index 0..s-1; elements with the
            # same label form one group, so groups get DISTINCT capacities by construction
            for lab in product(range(s), repeat=len(rest)):
                prods = [1] * s
                used = [False] * s
                for i, l in zip(rest, lab):
                    prods[l] *= fs[i]
                    used[l] = True
                if all(prods[t] <= caps[t] for t in range(s) if used[t]):
                    return True
    return False


def GS(M):
    return [d for d in range(2, M + 1) if not packable(d, M)]


if __name__ == "__main__":
    MMAX = int(sys.argv[1])
    out = sys.argv[2]
    os.makedirs(out, exist_ok=True)
    total = 0
    summ = open(os.path.join(out, "gs_summary.txt"), "w")
    sets = open(os.path.join(out, "gx_8sets.txt"), "w")
    largest_nonempty = None
    largest_with_set = None
    for M in range(2, MMAX + 1):
        G = GS(M)
        inG = M in G
        cnt = 0
        if inG and len(G) >= 8:
            others = [d for d in G if d != M]
            for c in combinations(others, 7):
                sets.write(" ".join(map(str, list(c) + [M])) + "\n")
                cnt += 1
            largest_with_set = M
        if G:
            largest_nonempty = M
        total += cnt
        if G:
            summ.write("M=%d |GS|=%d M_in_GS=%s n8sets=%d GS=%s\n" % (M, len(G), inG, cnt, G))
    summ.write("TOTAL 8-sets: %d\nlargest M with GS nonempty: %s\nlargest M with M in GS and |GS|>=8: %s\n" %
               (total, largest_nonempty, largest_with_set))
    summ.close()
    sets.close()
    print("TOTAL 8-sets:", total, "largest M with GS nonempty:", largest_nonempty,
          "largest M with an 8-set:", largest_with_set)
