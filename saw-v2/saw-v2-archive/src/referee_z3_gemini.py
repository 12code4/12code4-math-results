"""Independent referee script for SAW Z^3 loop-erasure lower bounds (Gemini).

This script DOES NOT import z3_lower.py or z3_certify.py.

It implements from scratch:
1. SRW critical Green function C(x) on Z^3 at z' = 1/6 using log-subdivided
   trapezoid integration + Euler-Maclaurin correction + asymptotic tail.
2. Non-backtracking edge Green function G_{ab}(x) on Z^3 at z_c = 1/5.
3. Taboo Schur complements for window taboo sets.
4. Lumped window automaton (first-appearance normal form) for k = 2..6.
5. Collatz-Wielandt spectral radius optimization over p to find lower bounds
   for mu(Z^3).
"""

import math
import time
import numpy as np
import scipy.special as sp


def directions_3d():
    """Returns the 6 unit vectors in Z^3."""
    dirs = []
    for i in range(3):
        for s in (1, -1):
            v = [0, 0, 0]
            v[i] = s
            dirs.append(tuple(v))
    return dirs


def srw_green_table_3d(R, h=0.02, vmin=-36.0, U=1e7):
    """Computes SRW Green function C(x) on Z^3 at z' = 1/6 for |x|_1 <= R."""
    v = np.arange(vmin, math.log(U) + 1e-12, h)
    u = np.exp(v)
    w = np.full(v.size, h)
    w[0] = w[-1] = h / 2.0
    w = w * u  # du = u dv

    f = np.empty((R + 1, u.size))
    for n in range(R + 1):
        f[n] = sp.ive(n, u)

    keys = []
    for a in range(R, -1, -1):
        for b in range(min(a, R - a), -1, -1):
            for c in range(min(b, R - a - b), -1, -1):
                keys.append((a, b, c))

    C = {}
    Ue = u[-1]
    c_pref = (2.0 * math.pi) ** (-1.5)

    for key in keys:
        prod = f[key[0]] * f[key[1]] * f[key[2]]
        integral = float(np.dot(w, prod))

        a1 = [(4.0 * n * n - 1.0) / 8.0 for n in key]
        a2 = [(4.0 * n * n - 1.0) * (4.0 * n * n - 9.0) / 128.0 for n in key]
        S1 = sum(a1)
        S2 = sum(a2) + a1[0] * a1[1] + a1[0] * a1[2] + a1[1] * a1[2]

        # Tail integral over [U, inf) of (2*pi*u)^(-1.5) (1 - S1/u + S2/u^2)
        tail = c_pref * (
            Ue ** (-0.5) / 0.5 - S1 * Ue ** (-1.5) / 1.5
            + S2 * Ue ** (-2.5) / 2.5
        )

        # Euler-Maclaurin end correction -(h^2 / 12) F'(v_max)
        dF = c_pref * (-0.5 * Ue ** (-0.5) + 1.5 * S1 * Ue ** (-1.5))
        em = -(h * h / 12.0) * dF

        C[key] = 3.0 * (integral + tail + em)

    return C


class NRW3D:
    """Non-backtracking (memory-2) walk edge Green function at z_c = 1/5."""

    def __init__(self, C_table):
        self.dirs = directions_3d()
        self.C_table = C_table
        self.z = 0.2  # 1/5
        z = self.z
        # K = z / ((1-z^2)(1+5z^2)) = 0.2 / (0.96 * 1.2) = 25 / 288
        self.K = z / ((1.0 - z * z) * (1.0 + 5.0 * z * z))

    def C(self, x):
        key = tuple(sorted((abs(c) for c in x), reverse=True))
        return self.C_table[key]

    def G(self, a_idx, b_idx, x):
        """Edge Green function G_{a,b}(x) from step a to b across x."""
        a = self.dirs[a_idx]
        b = self.dirs[b_idx]
        z = self.z

        def sub(u, v):
            return tuple(p - q for p, q in zip(u, v))

        def add(u, v):
            return tuple(p + q for p, q in zip(u, v))

        val = self.K * (
            self.C(sub(x, b)) - z * self.C(x)
            - z * self.C(add(sub(x, b), a)) + z * z * self.C(add(x, a))
        )

        if a_idx == b_idx and not any(x):
            val += 1.0 / (1.0 - z * z)
        if b == tuple(-c for c in a) and x == b:
            val -= z / (1.0 - z * z)

        return val

    def loop_weights(self, A):
        """Computes loop weights w(A, e) for all neighbours e not in A."""
        dirs = self.dirs
        Aset = set(A)
        K_states = [(h, a) for h in A for a in range(6)]
        U_states = [(f, f_idx) for f_idx, f in enumerate(dirs)
                    if f not in Aset]
        V_states = [((0, 0, 0), b_idx) for b_idx in range(6)]

        def get_mat(S1, S2):
            M = np.zeros((len(S1), len(S2)), dtype=float)
            for i, (h1, a1) in enumerate(S1):
                for j, (h2, a2) in enumerate(S2):
                    x = tuple(p - q for p, q in zip(h2, h1))
                    M[i, j] = self.G(a1, a2, x)
            return M

        GUV = get_mat(U_states, V_states)
        if K_states:
            GUK = get_mat(U_states, K_states)
            GKK = get_mat(K_states, K_states)
            GKV = get_mat(K_states, V_states)
            GUV = GUV - GUK @ np.linalg.solve(GKK, GKV)

        out = {}
        for e_idx, e in enumerate(dirs):
            if e in Aset:
                continue
            bad_b = dirs.index(tuple(-c for c in e))
            col_sum = GUV.sum(axis=0)
            valid_sum = col_sum.sum() - col_sum[bad_b]
            out[e] = 1.0 + self.z * valid_sum
        return out


def build_lumped_window_3d(k):
    """Builds lumped window automaton for Z^3 via normal form."""
    def canon(steps):
        relabel, sign, out = {}, {}, []
        for ax, sg in steps:
            if ax not in relabel:
                relabel[ax] = len(relabel)
                sign[ax] = sg
            out.append((relabel[ax], sg * sign[ax]))
        return tuple(out)

    def positions(steps):
        pos = [(0, 0, 0)]
        cur = pos[0]
        for ax, sg in steps:
            v = [0, 0, 0]
            v[ax] = sg
            cur = tuple(p + q for p, q in zip(cur, v))
            pos.append(cur)
        end = pos[-1]
        return [tuple(p - q for p, q in zip(v, end)) for v in pos[:-1]]

    init = ()
    index = {init: 0}
    states = [init]
    trans = []  # (src, dst, multiplicity, step_vector)

    i = 0
    while i < len(states):
        s = states[i]
        occ = set(positions(s))
        used = len({ax for ax, _ in s})
        moves = [((ax, sg), 1) for ax in range(used) for sg in (1, -1)]
        if used < 3:
            moves.append(((used, 1), 2 * (3 - used)))
        for (ax, sg), mult in moves:
            e = [0, 0, 0]
            e[ax] = sg
            if tuple(e) in occ:
                continue
            new_s = (list(s) + [(ax, sg)])[-k:]
            c = canon(new_s)
            if c not in index:
                index[c] = len(states)
                states.append(c)
            trans.append((i, index[c], mult, tuple(e)))
        i += 1
    return states, trans, positions


def get_transition_data(states, trans, positions_fn, nrw):
    """Computes weights and multiplicities for transitions."""
    wt_cache = {}
    w_list, mult_list = [], []
    for i, j, mult, e in trans:
        if i not in wt_cache:
            A = positions_fn(states[i])
            wt_cache[i] = nrw.loop_weights(A)
        w_list.append(wt_cache[i][e])
        mult_list.append(mult)
    return np.array(w_list), np.array(mult_list, dtype=float)


def compute_spectral_bound(states, trans, w_weights, mult, p):
    """Computes Collatz-Wielandt upper bound for spectral radius of T_p."""
    n = len(states)
    src = np.array([t[0] for t in trans])
    dst = np.array([t[1] for t in trans])

    vals = mult * (w_weights ** p)

    # Power iteration
    x = np.ones(n)
    for _ in range(20000):
        y = np.bincount(src, weights=vals * x[dst], minlength=n) + 0.5 * x
        y = np.maximum(y / y.max(), 1e-250)
        if np.max(np.abs(y - x) / y) < 1e-14:
            x = y
            break
        x = y

    Tx = np.bincount(src, weights=vals * x[dst], minlength=n)
    lam = float(np.max(Tx / x))
    bound = 5.0 * (5.0 / lam) ** (1.0 / (p - 1.0))
    return lam, bound


def optimize_holder_bound(states, trans, w_weights, mult):
    """Finds best p to maximize bound mu >= 5 * (5/lambda_p)^(1/(p-1))."""
    best_bound = 0.0
    best_p = 0.0
    best_lam = 0.0

    p_grid = [10.0, 15.0, 20.0, 22.0, 26.0, 38.0, 51.0, 100.0, 350.0]
    for p in p_grid:
        lam, bound = compute_spectral_bound(states, trans, w_weights, mult, p)
        if bound > best_bound:
            best_bound = bound
            best_p = p
            best_lam = lam

    p_min = max(2.0, best_p * 0.7)
    p_max = best_p * 1.4
    for p in np.linspace(p_min, p_max, 30):
        lam, bound = compute_spectral_bound(
            states, trans, w_weights, mult, float(p)
        )
        if bound > best_bound:
            best_bound = bound
            best_p = float(p)
            best_lam = lam

    return best_bound, best_p, best_lam


def main():
    print("=== Independent Referee (Gemini): Z^3 SAW Lower Bounds ===")
    t0 = time.time()

    # Step 1: Green Table
    R = 2 * 6 + 4  # R = 16
    print(f"1. Computing SRW Green function C(x) for |x|_1 <= {R}...")
    C_table = srw_green_table_3d(R)
    c0 = float(C_table[(0, 0, 0)])
    watson_c0 = 1.516386059151978018
    print(f"   C(0,0,0) = {c0:.12f} (Watson = {watson_c0:.12f}, "
          f"diff = {abs(c0 - watson_c0):.2e})")

    nrw = NRW3D(C_table)

    # Journal / Note values for comparison
    journal_vals = {
        2: 4.575356,
        3: 4.596585,
        4: 4.608096,
        5: 4.616630,
        6: 4.622312,
    }

    print("\n2. Re-deriving Z^3 lower bounds for k = 2..6:")
    hdr1 = f"{'k':<3} | {'States':<7} | {'Transitions':<12} | "
    hdr2 = (
        f"{'Opt p':<7} | {'Bound':<18} | {'Journal':<15} | {'Diff':<10}"
    )
    print(hdr1 + hdr2)
    print("-" * 85)

    all_match = True
    for k in range(2, 7):
        states, trans, pos_fn = build_lumped_window_3d(k)
        w_weights, mult = get_transition_data(states, trans, pos_fn, nrw)
        bound, best_p, best_lam = optimize_holder_bound(
            states, trans, w_weights, mult
        )
        j_val = journal_vals[k]
        diff = abs(bound - j_val)
        p_str = f"{best_p:.2f}"
        b_str = f"{bound:.6f}"
        jv_str = f"{j_val:.6f}"
        d_str = f"{diff:.2e}"
        row = (f"{k:<3} | {len(states):<7} | {len(trans):<12} | {p_str:<7} | "
               f"{b_str:<18} | {jv_str:<15} | {d_str:<10}")
        print(row)
        if diff > 1e-5:
            all_match = False

    print("-" * 85)
    print(f"Elapsed time: {time.time() - t0:.1f}s")
    if all_match:
        print("\nSUCCESS: All re-derived bounds match journal values!")
    else:
        print("\nWARNING: Some bounds differ from journal values.")


if __name__ == '__main__':
    main()
