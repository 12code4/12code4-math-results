"""Task 3: generate structured 7-sets (elements p, p^2, p*q, s*p*q, p*q*r on a
handful of primes from a band around sqrt(M/7)..sqrt(7M)), for the batch solver.

Two families:
  sys : systematic bipartite "light x heavy" graphs: light primes l_1..l_a,
        heavy primes h_1..h_b (consecutive primes near chosen centres), the 7
        elements = a chosen edge set of K_{a,b} plus singleton(s) h_j or h_j^2,
        or l_i^2, or s*l*h with s in {2,3}; all shapes with a+b <= 6.
  rnd : random sets from the element menu on 3..6 random band primes.
Output lines:  "<Tlist> <nodelimit> a1 ... a7"
usage: python3 gen3.py seed Mmin Mmax count_rnd Tlist nodelimit > file
"""
import sys, random, math
from itertools import combinations

seed, Mmin, Mmax, nr = (int(a) for a in sys.argv[1:5])
Tlist = sys.argv[5]
lim = sys.argv[6]
random.seed(seed)


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(int(math.sqrt(7 * Mmax)) + 2000)
seen = set()


def emit(A):
    A = sorted(set(A))
    if len(A) != 7 or A[0] < 2:
        return
    M = A[-1]
    if not (Mmin <= M <= Mmax):
        return
    key = tuple(A)
    if key in seen:
        return
    seen.add(key)
    print(Tlist, lim, " ".join(map(str, A)))


def near(c, k, avoid=()):
    """k consecutive primes starting near c"""
    i = min(range(len(PR)), key=lambda t: abs(PR[t] - c))
    out = []
    while len(out) < k and i < len(PR):
        if PR[i] not in avoid:
            out.append(PR[i])
        i += 1
    return out


# systematic family: for target M, light ~ M^(1/2)/r, heavy ~ M^(1/2)*r
out_sys = 0
Ms = sorted(set(int(Mmin * (Mmax / Mmin) ** (t / 24)) for t in range(25)))
for Mt in Ms:
    for ratio in (1.05, 1.2, 1.5, 2.0, 3.0):
        root = math.sqrt(Mt)
        for a in (1, 2, 3, 4):
            for b in (1, 2, 3):
                if a + b > 6:
                    continue
                L = near(root / ratio, a)
                H = near(root * ratio, b, avoid=L)
                edges = [l * h for l in L for h in H]
                extras = [h for h in H] + [h * h for h in H] + [l * l for l in L] + \
                         [s * l * h for s in (2, 3) for l in L for h in H] + [l for l in L]
                # all subsets of edges of size >= 7 - 2, completed by extras
                for ne in range(max(0, 7 - 2), min(7, len(edges)) + 1):
                    combs = list(combinations(edges, ne))
                    random.shuffle(combs)
                    for E in combs[:6]:
                        need = 7 - ne
                        if need == 0:
                            emit(E)
                            continue
                        exs = [x for x in extras if x not in E]
                        for X in list(combinations(exs, need))[:12]:
                            emit(list(E) + list(X))
                            out_sys += 1

# random family
for _ in range(nr):
    Mt = int(math.exp(random.uniform(math.log(Mmin), math.log(Mmax))))
    lo = int(math.sqrt(Mt / 7))
    hi = int(math.sqrt(7 * Mt))
    band = [p for p in PR if lo <= p <= hi]
    if len(band) < 6:
        continue
    r = random.randint(3, 6)
    ps = random.sample(band, r)
    menu = set()
    for p in ps:
        menu.add(p)
        if p * p <= Mt:
            menu.add(p * p)
    for p, q in combinations(ps, 2):
        for s in (1, 2, 3):
            if s * p * q <= Mt:
                menu.add(s * p * q)
    for p, q, w in combinations(ps, 3):
        if p * q * w <= Mt:
            menu.add(p * q * w)
    menu = sorted(menu)
    if len(menu) < 7:
        continue
    # bias toward large elements
    big = [m for m in menu if m > Mt / 4]
    k = min(len(big), random.randint(4, 7))
    A = random.sample(big, k) + random.sample([m for m in menu if m not in big] or big, 0)
    rest = [m for m in menu if m not in A]
    while len(A) < 7 and rest:
        A.append(rest.pop(random.randrange(len(rest))))
    emit(A)
