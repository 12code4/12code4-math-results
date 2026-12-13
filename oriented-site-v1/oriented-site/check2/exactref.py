"""Exact rational versions of the fast algorithm (same algorithm as fastcheck.bound, no rounding),
plus a closed-form exact evaluator used for whole certificates (big integers, one common denominator)."""
from fractions import Fraction as F


def exact_fast(h, k, p):
    """Transform + backward recursion in exact Fractions. Returns list E_s[dr + h(s')]."""
    n = k - 1
    size = 1 << n
    G = [F(x) for x in h]
    for i in range(n):
        bit = 1 << i
        for x in range(size):
            if x & bit:
                G[x] = (1 - p) * G[x ^ bit] + p * G[x]
    out = []
    for s in range(size):
        W = 1 | (s << 1) | (((1 << (2 * k + 2)) - 1) & ~((1 << k) - 1))
        Dv = W | (W << 1)
        R = G[size - 1] - 2 * (1 - p) / p
        for j in range(k - 1, -1, -1):
            if (Dv >> j) & 1:
                R = p * G[(Dv >> (j + 1)) & (size - 1)] + (1 - p) * (R - 2)
            else:
                R = R - 2
        out.append(1 + R)
    return out


def exact_closed_form(H, k, a, m, sc, progress=False):
    """Exact max_s D(s) for an integer certificate, D(s) = E_s[dr + h(s')] - h(s).
    Closed form: E[J] = sum_{m=1}^{k-1} (1-p)^{n_m} + (1-p)^{n_k}/p,
    E h(s') = sum_{j<=k-2} [q_j>0] p (1-p)^{n_j} G(M_j) + (1-p)^{n_{k-1}} G(full),
    n_j = #{i<j : q_i > 0}.  Everything over the common denominator Den = a * N^(2k-1) * 2^sc.
    Returns (max numerator, Den, argmax list)."""
    N = 1 << m
    b = N - a
    n = k - 1
    size = 1 << n
    # G scaled by N^n * 2^sc (integers)
    G = [int(x) for x in H]
    for i in range(n):
        bit = 1 << i
        for x in range(size):          # first the 'bit on' entries (they read the old 'off' values)
            if x & bit:
                G[x] = b * G[x ^ bit] + a * G[x]
        for x in range(size):          # then rescale the 'bit off' entries by N
            if not x & bit:
                G[x] = N * G[x]
    # Den = a * N^k * N^n * 2^sc ; G(M) = G[M] / (N^n 2^sc)
    Nn = N ** n
    Den = a * N ** k * Nn * (1 << sc)
    gfac = a * N ** k               # multiply G-numerators by this to reach Den
    one = Den
    bpow = [b ** i for i in range(k + 2)]
    Npow = [N ** i for i in range(k + 2)]
    best = None; arg = []
    for s in range(size):
        W = 1 | (s << 1) | (((1 << (2 * k + 2)) - 1) & ~((1 << k) - 1))
        Dv = W | (W << 1)
        cnt = 0
        EJ = 0          # times Den
        Eh = 0          # times Den
        for j in range(0, k + 1):
            # here cnt = n_j
            if j >= 1:
                # term (1-p)^{n_j} for j = 1..k-1 ; tail (1-p)^{n_k}/p at j = k
                if j <= k - 1:
                    EJ += Den // Npow[cnt] * bpow[cnt]
                else:
                    EJ += (Den // (Npow[cnt] * a)) * N * bpow[cnt]
            if j <= k - 2 and (Dv >> j) & 1:
                M = (Dv >> (j + 1)) & (size - 1)
                # p (1-p)^cnt G(M) = a b^cnt / N^{cnt+1} * G[M]/(Nn 2^sc)
                Eh += a * bpow[cnt] * G[M] * (a * N ** (k - cnt - 1))
            if j == k - 1:
                Eh += bpow[cnt] * G[size - 1] * (a * N ** (k - cnt))
            if (Dv >> j) & 1:
                cnt += 1
        D = one - 2 * EJ + Eh - int(H[s]) * (Den >> sc)
        if best is None or D > best:
            best = D; arg = [s]
        elif D == best:
            arg.append(s)
        if progress and s % 100000 == 0:
            print('  exact', s, flush=True)
    return best, Den, arg
