"""Memory-2 (non-backtracking) loop weights with taboo set and end constraint.

w(A, b) := sum over NRW loops L at 0 (length 0 allowed, weight z^|L|) whose interior
vertices avoid A and whose penultimate vertex is != b (i.e. last step c != -b).

Own derivation:
  edge state (h, a) = at h, arrived by step a; NRW kernel (h,a) -> (h+c, c), c != -a, weight z.
  G_ab(x) = sum_paths (0,a) -> (x,b) z^len  (incl. length 0)
  Lemma A closed form (notes Sec. 3), checked here against the resolvent equation
  G_ab(x) = delta_ab delta_x0 + z sum_{c != -a} G_cb(x - c), and against brute force.
  Taboo: K = {(y, a): y in A, a any direction} (all edge states located in A);
  G^A(s,t) = G(s,t) - G[s,K] G[K,K]^{-1} G[K,t]  (first entrance into K).
  Loops of length >= 1: z * sum_{c1 not in A} sum_{c != -b} G^A((c1,c1) -> (0,c)).
Linear algebra in Arb (python-flint) at 'prec' bits, with every C value given a radius
'crad' (the assumed bound on the quadrature error), so the output balls are rigorous
*conditional on* |C_computed - C_true| <= crad.
"""
import mpmath
from flint import arb, arb_mat, ctx


def dirs_of(d):
    out = []
    for i in range(d):
        for s in (1, -1):
            v = [0] * d; v[i] = s; out.append(tuple(v))
    return out


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


class EdgeGreen:
    def __init__(self, d, z, Cfun, crad=0, prec=160):
        """z: mpmath number; Cfun(x) -> mpmath value of C_0(x; z') with z' = z/(1+(2d-1)z^2)."""
        ctx.prec = prec
        self.d = d
        self.zm = mpmath.mpf(z)
        self.z = arb(mpmath.nstr(self.zm, 60))
        zz = self.z
        self.K = zz / ((1 - zz * zz) * (1 + (2 * d - 1) * zz * zz))
        self.inv1mz2 = 1 / (1 - zz * zz)
        self.Cfun = Cfun
        self.crad = crad
        self.cc = {}
        self.dirs = dirs_of(d)

    def C(self, x):
        key = tuple(sorted(abs(c) for c in x))
        v = self.cc.get(key)
        if v is None:
            m = self.Cfun(key)
            v = arb(mpmath.nstr(m, 50), self.crad) if self.crad else arb(mpmath.nstr(m, 50))
            self.cc[key] = v
        return v

    def Cm(self, x):
        """mpmath value (for resolvent checks)."""
        return self.Cfun(tuple(sorted(abs(c) for c in x)))

    def G(self, a, b, x):
        z = self.z
        v = self.K * (self.C(sub(x, b)) - z * self.C(x) - z * self.C(add(sub(x, b), a)) + z * z * self.C(add(x, a)))
        zero = tuple([0] * self.d)
        if a == b and x == zero:
            v += self.inv1mz2
        if b == neg(a) and x == b:
            v -= z * self.inv1mz2
        return v

    def Gm(self, a, b, x):
        z = self.zm
        Kc = z / ((1 - z * z) * (1 + (2 * self.d - 1) * z * z))
        v = Kc * (self.Cm(sub(x, b)) - z * self.Cm(x) - z * self.Cm(add(sub(x, b), a)) + z * z * self.Cm(add(x, a)))
        zero = tuple([0] * self.d)
        if a == b and x == zero:
            v += 1 / (1 - z * z)
        if b == neg(a) and x == b:
            v -= z / (1 - z * z)
        return v

    def resolvent_residual(self, a, b, x):
        z = self.zm
        zero = tuple([0] * self.d)
        rhs = (1 if (a == b and x == zero) else 0)
        for c in self.dirs:
            if c == neg(a):
                continue
            rhs += z * self.Gm(c, b, sub(x, c))
        return self.Gm(a, b, x) - rhs

    def Gs(self, s, t):
        """s=(pos,a), t=(pos,b)"""
        return self.G(s[1], t[1], sub(t[0], s[0]))

    def loop_weights(self, A, steps):
        """returns {b: arb w(A,b)} for b in steps."""
        A = [tuple(y) for y in A]
        Aset = set(A)
        zero = tuple([0] * self.d)
        assert zero not in Aset
        Kst = [(y, a) for y in A for a in self.dirs]
        S = [(c, c) for c in self.dirs if c not in Aset]
        E = {c: (zero, c) for c in self.dirs}
        n = len(Kst)
        # row vector u_k = sum_s G(s,k);  for each end state c: column v^c_k = G(k,(0,c)); direct S->E sums
        Ec = {c: [self.Gs(k, E[c]) for k in Kst] for c in self.dirs}
        direct = {c: sum((self.Gs(s, E[c]) for s in S), arb(0)) for c in self.dirs}
        if n:
            M = arb_mat(n, n)
            for i, ki in enumerate(Kst):
                for j, kj in enumerate(Kst):
                    M[i, j] = self.Gs(ki, kj)
            U = arb_mat(n, 1)
            for i, k in enumerate(Kst):
                U[i, 0] = sum((self.Gs(s, k) for s in S), arb(0))
            # solve M^T y = U  => u M^{-1} v = y^T v
            Y = M.transpose().solve(U)
            corr = {c: sum((Y[i, 0] * Ec[c][i] for i in range(n)), arb(0)) for c in self.dirs}
        else:
            corr = {c: arb(0) for c in self.dirs}
        Lc = {c: self.z * (direct[c] - corr[c]) for c in self.dirs}
        out = {}
        for b in steps:
            b = tuple(b)
            out[b] = 1 + sum((Lc[c] for c in self.dirs if c != neg(b)), arb(0))
        return out
