"""Turn a C-solver witness (per-prime valuation patterns on positions 1..M)
into an explicit x by CRT, then re-verify h(A, I_x) on the actual integers with
the independent Python DP (hdp.py).

usage: python3 witness.py <hmax output file> a1 ... an
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from hdp import demand, h_window, vp


def crt(rs):
    x, m = 0, 1
    for r, q in rs:
        # solve x + m*t = r mod q
        t = ((r - x) * pow(m, -1, q)) % q
        x += m * t
        m *= q
    return x % m, m


def residue_for(p, e, M, pat):
    L = 0
    while p ** (L + 1) <= M:
        L += 1
    cap = min(e, L + 2)
    want = {i: 0 for i in range(1, M + 1)}
    want.update(pat)

    # lift level by level: r mod p^j must make {i : p^j | r+i} = {i : want_i >= j}
    def dfs(r, j):
        if j > cap:
            return r
        q = p ** j
        target = sorted(i for i in range(1, M + 1) if want[i] >= j)
        for t in range(p):
            rr = r + t * p ** (j - 1)
            got = [i for i in range(1, M + 1) if (rr + i) % q == 0]
            if got == target:
                res = dfs(rr, j + 1)
                if res is not None:
                    return res
        return None

    r = dfs(0, 1)
    if r is None:
        raise ValueError("no residue for prime %d" % p)
    return r, p ** cap


def parse(fname):
    blocks = []
    cur = None
    for line in open(fname):
        if line.startswith("WITNESS"):
            cur = {"M": int(line.split("M=")[1].split()[0])}
            blocks.append(cur)
        elif line.startswith("PRIME") and cur is not None:
            head, rest = line.split(":", 1)
            _, p, e = head.split()
            pat = {}
            for tok in rest.split():
                i, v = tok.split(":")
                pat[int(i)] = int(v)
            cur[(int(p), int(e))] = pat
    return blocks


if __name__ == "__main__":
    fname = sys.argv[1]
    A = [int(a) for a in sys.argv[2:]]
    w = parse(fname)[-1]
    M = w.pop("M")
    rs = [residue_for(p, e, M, pat) for (p, e), pat in w.items()]
    x, Q = crt(rs)
    h, B = h_window(A, x)
    E = demand(A)
    P = 1
    for a in A:
        P *= a
    prodB = 1
    for b in B:
        prodB *= b
    assert all(x + 1 <= b <= x + M for b in B)
    print("A =", A, "M =", M)
    print("x =", x, " window = [%d, %d]" % (x + 1, x + M))
    print("h(A, I_x) by DP =", h)
    print("optimal B =", B, " |B| =", len(B), " P | prod B:", prodB % P == 0)
