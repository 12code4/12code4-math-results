"""Referee (Theorem D): own Ponitz-Tittmann memory-k automaton on Z^d.

State = suffix of the walk (tuple of signed axis steps, oldest first), trimmed by
  pop oldest step while  len(suffix) + L1(oldest vertex, endpoint) > k,
lumped under the hyperoctahedral group by first-appearance normal form
(axes renumbered 1,2,.. in order of first use, first use taken positive).
Written independently of hd_uniform_*.py (not read before this file was done).

build(k, dcap=None):
  dcap=None : symbolic d. Returns states, used[s], fresh[s] (child index of the
              fresh-axis move, multiplicity q-2u with q=2d), and 'used-axis' edges.
  dcap=d    : concrete d; fresh move only if u < d (multiplicity 2(d-u)).
"""
import sys

def normalize(steps):
    mp = {}
    out = []
    nxt = 1
    for s in steps:
        a = s if s > 0 else -s
        if a not in mp:
            mp[a] = (nxt, 1 if s > 0 else -1)
            nxt += 1
        i, sg = mp[a]
        out.append(i * sg if s > 0 else -i * sg)
    return tuple(out), nxt - 1

def child(steps, e, k):
    """walk suffix `steps` extended by step e; None if self-intersecting; else trimmed (unnormalised)."""
    # positions relative to endpoint, computed backwards
    pos = {}
    cur = {}
    # vertex list from endpoint backwards: endpoint at origin
    verts = [()]
    c = {}
    for s in reversed(steps):
        a = s if s > 0 else -s
        c = dict(c)
        c[a] = c.get(a, 0) - (1 if s > 0 else -1)
        verts.append(frozenset((kk, v) for kk, v in c.items() if v))
    a = e if e > 0 else -e
    newend = frozenset([(a, 1 if e > 0 else -1)])
    for v in verts[1:]:
        if v == newend:
            return None
    st = list(steps) + [e]
    # positions relative to new endpoint: v - newend
    m = len(st)
    # oldest vertex index m (from new end): verts[-1] is oldest relative to old endpoint
    i = 0  # number popped
    while m - i > 0:
        old = dict(verts[len(verts) - 1 - i])  # vertex at age (m - i) wrt new endpoint
        old[a] = old.get(a, 0) - (1 if e > 0 else -1)
        L1 = sum(abs(v) for v in old.values())
        if (m - i) + L1 > k:
            i += 1
        else:
            break
    return tuple(st[i:])

def build(k, dcap=None, verbose=False):
    idx = {(): 0}
    states = [()]
    used = [0]
    fresh = []
    erow, ecol = [], []
    qi = 0
    while qi < len(states):
        s = states[qi]
        u = used[qi]
        moves = [ax * sg for ax in range(1, u + 1) for sg in (1, -1)]
        targets = []
        for e in moves:
            ch = child(s, e, k)
            if ch is None:
                continue
            targets.append(ch)
        fc = None
        if dcap is None or u < dcap:
            fc = child(s, u + 1, k)
        res = []
        for ch in targets + ([fc] if fc is not None else []):
            nf, uu = normalize(ch)
            j = idx.get(nf)
            if j is None:
                j = len(states)
                idx[nf] = j
                states.append(nf)
                used.append(uu)
            res.append(j)
        nt = len(targets)
        for j in res[:nt]:
            erow.append(qi); ecol.append(j)
        fresh.append(res[nt] if fc is not None else -1)
        qi += 1
        if verbose and qi % 50000 == 0:
            print(qi, len(states), file=sys.stderr, flush=True)
    return states, used, fresh, erow, ecol

if __name__ == "__main__":
    for k in map(int, sys.argv[1:]):
        st, u, f, r, c = build(k)
        print(k, len(st), max(u), len(r))
