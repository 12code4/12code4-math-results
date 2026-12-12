"""refg7m_brute_m2_claude.py -- brute-force H_M(D) for tiny demands, straight from the
definition: every offset x in [0, prod p^e_p) (valuations capped at e_p repeat with that
period), h by trying all subsets of increasing size. Referee of Entry 150, machine 2.
Usage: python3 refg7m_brute_m2_claude.py NTESTS SEED  -> prints 'max M p e ...' lines and
their brute values to stdout as  '<line>\t<H>'."""
import sys, random, itertools
def v(n, p, cap):
    c = 0
    while c < cap and n % p == 0:
        n //= p; c += 1
    return c
def H(M, dem):
    L = 1
    for p, e in dem: L *= p ** e
    best = 0
    for x in range(L):
        vecs = []
        for t in range(x + 1, x + M + 1):
            vec = tuple(v(t, p, e) for p, e in dem)
            if any(vec): vecs.append(vec)
        h = None
        for s in range(0, M + 1):
            for B in itertools.combinations(vecs, s):
                if all(sum(b[k] for b in B) >= dem[k][1] for k in range(len(dem))):
                    h = s; break
            if h is not None: break
        best = max(best, h)
    return best
if __name__ == "__main__":
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    rnd = random.Random(seed)
    primes = [2, 3, 5, 7, 11, 13]
    done = 0
    while done < n:
        M = rnd.randint(4, 30)
        k = rnd.randint(1, 4)
        ps = sorted(rnd.sample(primes, k))
        dem = [(p, rnd.randint(1, 4 if p == 2 else 3 if p == 3 else 2)) for p in ps]
        L = 1
        for p, e in dem: L *= p ** e
        if L > 4000: continue
        # demand must be feasible: e_p <= sum of v_p over every window, else H infinite
        feas = all(sum(v(t, p, 99) for t in range(1, M + 1)) >= e for p, e in dem) and \
               all(min(sum(v(t, p, 99) for t in range(x + 1, x + M + 1)) for x in range(p ** (e + 1))) >= e for p, e in dem)
        if not feas: continue
        line = "max %d " % M + " ".join("%d %d" % pe for pe in dem)
        print(line + "\t" + str(H(M, dem)), flush=True)
        done += 1
