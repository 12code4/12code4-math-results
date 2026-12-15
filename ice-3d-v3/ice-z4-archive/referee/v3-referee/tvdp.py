# Referee's own exact evaluator of (T V)(b) = sum_a T(b,a) V(a), T(b,a) = #orientations of H
# with in-degree 3 - b_s + a_s at every site (6-regular simple H). Arithmetic mod a prime p.
# State per site: u_s = a_s + 3 - (#processed edges oriented into s); final u_s = b_s.
import numpy as np
def window(k, fixa=None, fixb=None):
    lo, hi = max(0, 3-k), min(4, 7-k)
    if fixa is not None: lo, hi = max(lo, fixa+3-k), min(hi, fixa+3)
    if fixb is not None: lo, hi = max(lo, fixb), min(hi, fixb+6-k)
    return lo, hi
def tv_mod(n, order, Varr, p, fixA=None):
    """Varr: ndarray shape (2,)*n indexed by a (int64/uint64 values mod p).
    fixA: dict site->alpha (restrict a_s=alpha). Returns ndarray shape (2,)*n over b (mod p)."""
    fixA = fixA or {}
    k = [0]*n
    W = [window(0, fixA.get(s)) for s in range(n)]
    sl = tuple(slice(fixA[s], fixA[s]+1) if s in fixA else slice(0, 2) for s in range(n))
    cur = np.ascontiguousarray(Varr[sl], dtype=np.uint64) % np.uint64(p)
    P = np.uint64(p)
    for (s, t) in order:
        k[s] += 1; k[t] += 1
        Wn = list(W)
        Wn[s] = window(k[s], fixA.get(s)); Wn[t] = window(k[t], fixA.get(t))
        shape = tuple(h-l+1 for l, h in Wn)
        new = np.zeros(shape, dtype=np.uint64)
        for into in (s, t):          # edge oriented into `into`: old u_into = new u_into + 1
            nsl = []; osl = []; ok = True
            for x in range(n):
                L, H = W[x]; Ln, Hn = Wn[x]; d = 1 if x == into else 0
                lo_, hi_ = max(Ln, L-d), min(Hn, H-d)
                if lo_ > hi_: ok = False; break
                nsl.append(slice(lo_-Ln, hi_-Ln+1)); osl.append(slice(lo_+d-L, hi_+d-L+1))
            if not ok: continue
            nv = new[tuple(nsl)]
            nv += cur[tuple(osl)]
            np.subtract(nv, P, out=nv, where=nv >= P)
        cur = new; W = Wn
    assert all(x == 6 for x in k)
    assert all(w == (0, 1) for w in W)
    return cur
def vertex_sweep(n, E):
    order = []; added = set()
    for v in range(n):
        for (a, b) in E:
            if (a == v and b in added) or (b == v and a in added): order.append((a, b))
        added.add(v)
    assert len(order) == len(E)
    return order
