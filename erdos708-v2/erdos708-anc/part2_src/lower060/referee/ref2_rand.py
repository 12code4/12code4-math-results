# Referee 2: float random test of the X6C Case 1 chain (Y >= 3 tau) on synthetic class data (not real GS data).
# For random M in [0.6 n^2, n^2), r classes with y_i in [M^(1/3), tau], Y = sum y_i >= 3 tau, Lambda with
# Y/A < Lambda (Lemma A) and k <= min(n, Lambda/T):
#   lhs = k (Lambda + r(r-1) + sum y_i^2 (Y - y_i)/M) / Lambda^2
#   rhs = max over t in {tau(M), M^(1/3)} of k (A^2/t^2 + A^2 t/M) + (k/Lambda)(1 - A/t - A t^2/M)   (chain, before k <= n)
#   rhs0 = condition (A) at M0 with A = A(M0), t in {tau0, M0^(1/3)}  (after k <= n, x <= 1/T and M -> M0)
# Checks lhs <= rhs and rhs <= rhs0 (the latter is what M -> M0 claims for these values).
import random, math
rnd = random.Random(2026)
bad1 = bad2 = tests = 0; worst1 = worst2 = 0.0
for it in range(200000):
    n = rnd.randint(90, 446); c = rnd.choice([0.6, 0.62, 0.65]); M0 = c * n * n
    M = rnd.uniform(M0, n * n); tau = M / (2 * n); m = M ** (1 / 3)
    if m > tau: continue
    T = rnd.uniform(1.5, 4.0)
    A0 = 1 + min(1 / math.sqrt(M0 / n), 1 / (M0 ** (1 / 3) - 1))
    r = rnd.randint(1, 60); ys = [rnd.choice([m, tau, rnd.uniform(m, tau)]) for _ in range(r)]
    Y = sum(ys)
    if Y < 3 * tau: continue
    Lam = rnd.uniform(Y / A0, Y / A0 * rnd.choice([1.0001, 1.01, 1.2, 2]))
    kmax = min(n, Lam / T)
    if kmax < 1: continue
    k = rnd.choice([kmax, rnd.uniform(1, kmax)])
    lhs = k * (Lam + r * (r - 1) + sum(y * y * (Y - y) for y in ys) / M) / Lam ** 2
    rhs = max(k * (A0 ** 2 / t ** 2 + A0 ** 2 * t / M) + (k / Lam) * (1 - A0 / t - A0 * t * t / M) for t in (tau, m))
    t0s = (M0 / (2 * n), M0 ** (1 / 3))
    rhs0 = max(n * (A0 ** 2 / t ** 2 + A0 ** 2 * t / M0) + max(0, 1 - A0 / t - A0 * t * t / M0) / T for t in t0s)
    tests += 1
    if lhs > rhs * (1 + 1e-12): bad1 += 1
    if rhs > rhs0 * (1 + 1e-12) and (t0s[0] ** 2 >= 2 * n): bad2 += 1
    worst1 = max(worst1, lhs / rhs); worst2 = max(worst2, rhs / rhs0)
print('X6C Case 1 (Y >= 3 tau) random chain test: %d configurations; lhs > chain bound: %d (max ratio %.6f); '
      'chain bound > condition (A) at M0: %d (max ratio %.6f)' % (tests, bad1, worst1, bad2, worst2))
