"""Growth-rate estimate (floats) and rigorous certificate (exact fmpq) for the window grammar."""
import sys, time, json, gzip, itertools
import numpy as np
from flint import fmpq
from grammar import build, phi, Geometry, bits, submasks


def jvp(S, U, v):
    V = np.zeros(S["nslots"]); dV = np.zeros(S["nslots"])
    V[S["start_slot"]] = 1.0
    for src, dst, ch in S["stages"]:
        if len(src):
            n = len(V)
            dV += np.bincount(dst, weights=dV[src] * U[ch] + V[src] * v[ch], minlength=n)
            V += np.bincount(dst, weights=V[src] * U[ch], minlength=n)
    return np.bincount(S["final_type"], weights=dV[S["final_slot"]], minlength=len(U))


def jac(S, U):
    T = len(U)
    J = np.zeros((T, T))
    e = np.zeros(T)
    for i in range(T):
        e[i] = 1.0
        J[:, i] = jvp(S, U, e)
        e[i] = 0.0
    return J


def fixed_point(S, x, U0=None, it_plain=200, newton=30):
    T = len(S["types"])
    U = np.zeros(T) if U0 is None else U0.copy()
    for _ in range(it_plain):
        U = x * phi(S, U)
    for _ in range(newton):
        F = x * phi(S, U) - U
        if np.max(np.abs(F)) < 1e-15 * max(1, U.max()):
            break
        J = x * jac(S, U)
        U = U - np.linalg.solve(J - np.eye(T), F)
        if not np.all(np.isfinite(U)) or U.min() < 0:
            return None
    F = x * phi(S, U) - U
    if np.max(np.abs(F)) > 1e-12 * max(1, U.max()):
        return None
    return U


def rho(S, x, U):
    J = x * jac(S, U)
    return max(abs(np.linalg.eigvals(J)))


def estimate(S, x_lo, U):
    """Near a square-root singularity 1-rho(x) ~ a*sqrt(xc-x): fit (1-rho)^2 linearly in x
    on points just below the bisection's lower end x_lo and extrapolate to zero."""
    pts = []
    for k in [7.0, 7.5, 8.0, 8.5, 9.0]:
        x = x_lo * (1 - 10 ** (-k))
        Ux = fixed_point(S, x, U, it_plain=0, newton=20)
        if Ux is None:
            continue
        pts.append((x, 1 - rho(S, x, Ux)))
    xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts]) ** 2
    c = np.polyfit(xs - xs[-1], ys, 1)
    xc = xs[-1] - c[1] / c[0]
    return xc, pts


def to_q(v, bitsprec=60):
    return fmpq(int(round(v * 2 ** bitsprec)), 2 ** bitsprec)


def exact_phi(S, Uq):
    V = [fmpq(0)] * S["nslots"]
    for s in S["start_slot"]:
        V[int(s)] = fmpq(1)
    for src, dst, ch in S["stages"]:
        for a, b, c in zip(src.tolist(), dst.tolist(), ch.tolist()):
            V[b] += V[a] * Uq[c]
    out = [fmpq(0)] * len(Uq)
    for s, t in zip(S["final_slot"].tolist(), S["final_type"].tolist()):
        out[t] += V[s]
    return out


def brute_phi_float(d, types, tid, U, max_combos):
    """Cross-check of the DP: enumerate every tuple of child sets explicitly (no merging)."""
    G = Geometry(d)
    out = np.full(len(types), np.nan)
    for ti, (K, A) in enumerate(types):
        Ks = bits(K)
        if np.prod([2.0 ** bin(a).count("1") for a in A]) > max_combos:
            continue
        Kbits = G.bit_origin
        for z in Ks:
            Kbits |= G.bit_dir[z]
        tot = 0.0
        for choice in itertools.product(*[submasks(a) for a in A]):
            C = 0
            prod = 1.0
            for z, Sz in zip(Ks, choice):
                Q = Kbits | C
                Aw = []
                for w in bits(Sz):
                    Aw.append(G.allowed(z, w, Q))
                    Q |= G.bit_zw[z][w]
                prod *= U[tid[(Sz, tuple(Aw))]]
                for w in bits(Sz):
                    C |= G.bit_zw[z][w]
            tot += prod
        out[ti] = tot
    return out


def run(d, bracket, target_digits=5, log=print, max_combos=200000):
    t0 = time.time()
    S = build(d, verbose=False)
    T = len(S["types"])
    ntr = sum(len(st[0]) for st in S["stages"])
    log(f"d={d}: {T} types, {S['nslots']} DP slots, {ntr} transitions (build {S['build_time']:.1f}s)")
    # quick bracket by plain iteration, then refine
    lo, hi = bracket
    U = fixed_point(S, lo, None, it_plain=2000, newton=40)
    assert U is not None
    while (hi - lo) > 2e-11:
        mid = (lo + hi) / 2
        Um = fixed_point(S, mid, U, it_plain=0, newton=12)
        if Um is not None:
            lo, U = mid, Um
        else:
            hi = mid
    log(f"  bisection (Newton fixed point exists): x_c in [{lo:.12f}, {hi:.12f}] -> growth in [{1/hi:.9f}, {1/lo:.9f}]")
    xc, pts = estimate(S, lo, U)
    for x, r in pts:
        log(f"    x={x:.12f}  1-rho={r:.3e}")
    log(f"  extrapolated x_c = {xc:.13f}, growth estimate 1/x_c = {1/xc:.9f}")
    # DP cross-check against explicit enumeration
    tid = {t: i for i, t in enumerate(S["types"])}
    Ut = fixed_point(S, lo * (1 - 1e-3))
    B = brute_phi_float(d, S["types"], tid, Ut, max_combos)
    m = ~np.isnan(B)
    P_ = phi(S, Ut)
    diff = np.max(np.abs(B[m] - P_[m]) / P_[m])
    log(f"  DP vs explicit enumeration of Phi at a test point ({m.sum()} of {T} types, those with <= {max_combos} child-set tuples): max rel diff {diff:.2e}")
    # certificate: 1/x = ceil(1/x_c, 5 decimals) unless too tight, then the next one up
    scale = 10 ** target_digits
    g = int(np.ceil(scale / lo))
    while True:
        xq = fmpq(scale, g)
        xf = scale / g
        xp = (xf + lo) / 2
        Up = fixed_point(S, xp, U)
        if Up is None:
            g += 1
            continue
        Uq = [to_q(v) for v in Up]
        t1 = time.time()
        Ph = exact_phi(S, Uq)
        ok = all(xq * Ph[i] <= Uq[i] for i in range(T))
        allpos = all(u > 0 for u in Uq)
        worst = max(float(xq * Ph[i] / Uq[i]) for i in range(T))
        log(f"  exact check at x = {scale}/{g} (1/x = {g/scale:.{target_digits}f}): "
            f"{'PASS' if ok else 'FAIL'}; all U>0: {allpos}; max_i xPhi_i/U_i = {worst:.12f} ({time.time()-t1:.1f}s)")
        if ok:
            break
        g += 1
    tot = sum(Uq[i] for i in S["root_ids"])
    cert = {"d": d, "direction_order": "(+e1,-e1,+e2,-e2,...)", "x": str(xq),
            "types": [[K, list(A)] for K, A in S["types"]],
            "root_type_ids": list(map(int, S["root_ids"])),
            "U": [str(u) for u in Uq],
            "bound_on_total_GF_at_x": str(tot),
            "note": "type = (K bitmask of child directions, allowed-direction bitmask A_z for each z in K in D-order)"}
    log(f"  total GF at x <= {float(tot):.6f}; certified lambda_{d} <= {g/scale:.{target_digits}f}; total {time.time()-t0:.0f}s")
    return cert


if __name__ == "__main__":
    d = int(sys.argv[1])
    logf = open(sys.argv[2], "a") if len(sys.argv) > 2 else None

    def log(s):
        print(s, flush=True)
        if logf:
            logf.write(s + "\n"); logf.flush()
    br = {2: (0.2, 0.25), 3: (0.1075, 0.1085)}[d]
    cert = run(d, br, log=log)
    path = f"/home/user/math-lab/problems/polycubes/results/window-check-cert-d{d}.json.gz"
    with gzip.open(path, "wt") as f:
        json.dump(cert, f)
    log(f"  saved {path}")
