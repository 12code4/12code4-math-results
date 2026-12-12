"""N-relaxation of the window grammar, built with the fast family-type DP of src/window_check/grammar.py.

Relaxation (rule R1 = the lead's WINDOW_RULES=N): in the window of a grandchild x = u+z+w of u,
keep {u, u+z}, the children u+K of u and x's own earlier siblings u+z+w', but of the grandchildren
of u in EARLIER families keep only the cells u+z'+z (z' an earlier child direction), i.e. the
children of earlier siblings that sit next to u+z.  Dropping window cells only enlarges the language,
so the growth rate of this grammar is an upper bound for the full window grammar, hence for lambda_d.
mode='full' reproduces the checker's grammar exactly (for cross-checks).
"""
import sys, os, time
from array import array
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'window_check'))
from grammar import Geometry, bits, submasks, phi  # noqa: E402


def build(d, mode='N', verbose=True, store=True):
    G = Geometry(d)
    nd = G.nd
    t0 = time.time()
    # nmask[z]: cells u+z+z' (z' any direction, z' != -z)
    nmask = [0] * nd
    for z in range(nd):
        for zp in range(nd):
            nmask[z] |= G.bit_zw[z][zp]
    roots = G.root_types()
    tid, types, stack = {}, [], []

    def get(t):
        i = tid.get(t)
        if i is None:
            i = len(types); tid[t] = i; types.append(t); stack.append(i)
        return i

    root_ids = [get(t) for t in roots]
    stages = [(array('q'), array('q'), array('q')) for _ in range(nd)]
    nslots = 0
    start_slot = {}
    final_slots = []
    cache = {}
    ntr = [0]
    while stack:
        ti = stack.pop()
        K, A = types[ti]
        Ks = bits(K)
        start = nslots; nslots += 1; start_slot[ti] = start
        if not Ks:
            final_slots.append((start, ti)); continue
        Kbits = G.bit_origin
        for z in Ks:
            Kbits |= G.bit_dir[z]
        rel = [0] * (len(Ks) + 1)
        for j in range(len(Ks) - 1, -1, -1):
            z = Ks[j]
            if mode in ('N', 'N1'):
                m = nmask[z]
            else:
                m = 0
                for w in bits(A[j]):
                    for t in range(nd):
                        m |= G.block[(z, w, t)]
            rel[j] = rel[j + 1] | (m & G.norm2_bits)
        states = {0: start}
        for j, z in enumerate(Ks):
            new = {}
            src_l, dst_l, ch_l = stages[j]
            for C, slot in states.items():
                Cz = (C & nmask[z]) if mode in ('N', 'N1') else C
                for S in submasks(A[j]):
                    key = (Kbits, z, Cz, S)
                    r = cache.get(key)
                    if r is None:
                        Q = Kbits | Cz
                        Aw = []
                        for w in bits(S):
                            Aw.append(G.allowed(z, w, Q))
                            Q |= G.bit_zw[z][w]
                        own = 0
                        for w in bits(S):
                            own |= G.bit_zw[z][w]
                        r = ((S, tuple(Aw)), own)
                        cache[key] = r
                    ct, own = r
                    cid_ = get(ct)
                    Cn = ((C | own) if mode != 'N1' else own) & rel[j + 1]
                    ds = new.get(Cn)
                    if ds is None:
                        ds = nslots; nslots += 1; new[Cn] = ds
                    if store:
                        src_l.append(slot); dst_l.append(ds); ch_l.append(cid_)
                    else:
                        ntr[0] += 1
            states = new
        for C, slot in states.items():
            final_slots.append((slot, ti))
        if verbose and (len(types) % 50000 == 0 or (not store and len(types) % 5000 == 0)):
            print(f"  types={len(types)} pending={len(stack)} slots={nslots} trans={ntr[0]} t={time.time()-t0:.0f}s", flush=True)
    if not store:
        print(f"d={d} mode={mode}: types={len(types)} slots={nslots} transitions={ntr[0]} cache={len(cache)} t={time.time()-t0:.0f}s", flush=True)
        return None
    S = {"d": d, "mode": mode, "types": types, "root_ids": root_ids, "nslots": nslots,
         "start_slot": np.array([start_slot[i] for i in range(len(types))], dtype=np.int64),
         "stages": [tuple(np.frombuffer(a, dtype=np.int64) if len(a) else np.zeros(0, dtype=np.int64) for a in st) for st in stages],
         "final_slot": np.array([s for s, _ in final_slots], dtype=np.int64),
         "final_type": np.array([t for _, t in final_slots], dtype=np.int64),
         "build_time": time.time() - t0}
    if verbose:
        ntr = sum(len(st[0]) for st in S["stages"])
        print(f"d={d} mode={mode}: types={len(types)} slots={nslots} transitions={ntr} build={S['build_time']:.1f}s", flush=True)
    return S


def converges(S, x, inner=200000, tol=1e-14):
    U = np.zeros(len(S["types"]))
    for it in range(inner):
        Un = x * phi(S, U)
        if not np.all(np.isfinite(Un)) or Un.max() > 1e9:
            return False, None
        if np.max(np.abs(Un - U)) <= tol * max(1.0, Un.max()):
            return True, Un
        U = Un
    return False, None


if __name__ == '__main__':
    d = int(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else 'N'
    S = build(d, mode)
