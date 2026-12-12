"""Type-free enumeration of N1-grammar trees (referee's own code).  Counts trees with n nodes.
Node x with parent w = v+z, grandparent v: children of x avoid N[P(x)],
P(x) = {v,w} u ch(v) u {children of w queued before x} u {v+z'+z if v+z' (the child of v
queued just before w) has a child in direction z}.  Root: any child set.  Root child x:
P = {r} u {earlier root children}.  Children queued in increasing direction index."""
import sys
sys.setrecursionlimit(10000)

def run(d, N, mode='N1'):
    D = 2 * d
    E = []
    for s in range(D):
        v = [0] * d; v[s // 2] = 1 if s % 2 == 0 else -1; E.append(tuple(v))
    add = lambda a, b: tuple(p + q for p, q in zip(a, b))
    def allowed(x, P):
        Ns = set()
        for p in P:
            Ns.add(p)
            for e in E: Ns.add(add(p, e))
        return [s for s in range(D) if add(x, E[s]) not in Ns]
    cnt = [0] * (N + 1)
    # node: dict pos, par, dir, kids(list of node ids, None until processed), allowed(list)
    nodes = []
    def subsets(lst):
        out = [[]]
        for a in lst:
            out += [o + [a] for o in out]
        return [sorted(o) for o in out]
    def rec(q):
        if q == len(nodes):
            cnt[len(nodes)] += 1; return
        w = nodes[q]
        room = N - len(nodes)
        for S in subsets(w['allowed']):
            if len(S) > room: continue
            base = len(nodes)
            for j, t in enumerate(S):
                x = add(w['pos'], E[t])
                if w['par'] is None:
                    P = [w['pos']] + [add(w['pos'], E[t2]) for t2 in S[:j]]
                else:
                    v = nodes[w['par']]
                    z = w['dir']
                    P = [v['pos'], w['pos']] + [nodes[c]['pos'] for c in v['kids']]
                    P += [add(w['pos'], E[t2]) for t2 in S[:j]]
                    sib = v['kids'].index(q)
                    prev = v['kids'][:sib] if mode == 'N' else v['kids'][max(0, sib - 1):sib]
                    for pi in prev:   # 'N1': only the immediately preceding sibling; 'N': all earlier
                        pr = nodes[pi]
                        if any(nodes[c]['dir'] == z for c in pr['kids']):
                            P.append(add(pr['pos'], E[z]))
                nodes.append(dict(pos=x, par=q, dir=t, kids=None, allowed=allowed(x, P)))
            w['kids'] = list(range(base, base + len(S)))
            rec(q + 1)
            w['kids'] = None
            del nodes[base:]
    nodes.append(dict(pos=tuple([0] * d), par=None, dir=None, kids=None, allowed=list(range(D))))
    rec(0)
    return cnt[1:]

if __name__ == '__main__':
    d, N = int(sys.argv[1]), int(sys.argv[2]); mode = sys.argv[3] if len(sys.argv) > 3 else 'N1'
    print(f"d={d} n<={N} mode={mode}: {run(d, N, mode)}", flush=True)
