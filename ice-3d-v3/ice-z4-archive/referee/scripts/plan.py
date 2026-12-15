"""Referee's own edge-order planner for the counter sweep (sizes only; nothing here affects correctness)."""
import math, random, sys
sys.path.insert(0, '.')
from lib import quotient_graph

D, H = 6, 3
def radix(r):
    lo = max(0, H - (D - r)); hi = min(1 + r, H + 1)
    return hi - lo + 1

def profile(n, E, order, Bset=()):
    r = [0] * n
    lg = [math.log2(radix(0))] * n
    cur = sum(lg)
    sizes = []
    for k in order:
        u, v = E[k]
        for x in (u, v):
            r[x] += 1
            new = 0.0 if (r[x] == D and x in Bset) else math.log2(radix(r[x]))
            cur += new - lg[x]; lg[x] = new
        sizes.append(cur)
    return sizes

def cost(n, E, order, Bset=()):
    s = profile(n, E, order, Bset)
    peak = max(s)
    work = sum(2 ** x for x in s)
    return peak, work

def anneal(n, E, order, iters=20000, seed=1, Bset=()):
    rng = random.Random(seed)
    best = order[:]; bp, bw = cost(n, E, best, Bset)
    cur = best[:]; cp, cw = bp, bw
    T = 1.0
    for it in range(iters):
        T = 1.0 * (1 - it / iters) + 0.01
        i, j = sorted(rng.sample(range(len(cur)), 2))
        cand = cur[:]
        if rng.random() < 0.5:
            cand[i], cand[j] = cand[j], cand[i]
        else:
            x = cand.pop(i); cand.insert(j, x)
        p, w = cost(n, E, cand, Bset)
        score_c = p + 0.3 * math.log2(w); score_o = cp + 0.3 * math.log2(cw)
        if score_c <= score_o or rng.random() < math.exp(-(score_c - score_o) / T):
            cur, cp, cw = cand, p, w
            if p + 0.3 * math.log2(w) < bp + 0.3 * math.log2(bw):
                best, bp, bw = cand[:], p, w
    return best, bp, bw

if __name__ == '__main__':
    n, E, _ = quotient_graph([[19, 0, 0], [3, 1, 0], [7, 0, 1]])
    # vertex order: positions on the circulant C19(1,4,6) after multiplying labels by 13, zig-zag around the cycle
    lab = [(13 * s) % 19 for s in range(n)]
    pos_of_label = {}
    zz = [0]
    for i in range(1, 10):
        zz += [i, 19 - i]
    zz = zz[:19]
    rank = {lbl: i for i, lbl in enumerate(zz)}
    vr = [rank[lab[s]] for s in range(n)]
    order = sorted(range(len(E)), key=lambda k: (max(vr[E[k][0]], vr[E[k][1]]), min(vr[E[k][0]], vr[E[k][1]])))
    p, w = cost(n, E, order)
    print("zigzag order: peak 2^%.2f  work %.3g" % (p, w))
    best, bp, bw = anneal(n, E, order, iters=int(sys.argv[1]) if len(sys.argv) > 1 else 20000)
    print("annealed: peak 2^%.2f work %.3g" % (bp, bw))
    # finishing order of sites (for B-splits)
    r = [0] * n; fin = []
    for k in best:
        for x in E[k]:
            r[x] += 1
            if r[x] == D: fin.append(x)
    print("finish order", fin)
    for kB in range(0, 5):
        Bs = set(fin[:kB])
        p2, w2 = cost(n, E, best, Bs)
        print("  B=%s: peak 2^%.2f (%.3g elems) work/run %.3g total %.3g" % (sorted(Bs), p2, 2 ** p2, w2, w2 * 2 ** kB))
    open('order19.txt', 'w').write(' '.join(map(str, best)) + '\n' + ' '.join(map(str, fin)) + '\n')
