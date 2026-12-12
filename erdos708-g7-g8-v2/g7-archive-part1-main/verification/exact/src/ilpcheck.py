"""Third method for a single explicit window: integer program (CBC via pulp).
min sum z_t  s.t.  sum_t min(v_p(t), e_p) z_t >= e_p for every p | P,  z in {0,1}.
Also checks feasibility of |B| <= k-1 directly (should be infeasible) and prints
factorizations of the optimal cover found by the DP.
usage: python3 ilpcheck.py x a1 ... an
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import pulp
from hdp import demand, vp, h_window, factor

x = int(sys.argv[1])
A = [int(a) for a in sys.argv[2:]]
M = max(A)
E = demand(A)
items = {}
for i in range(1, M + 1):
    t = x + i
    vec = {p: min(vp(t, p), e) for p, e in E.items()}
    if any(vec.values()):
        items[t] = vec


def solve(cap=None):
    prob = pulp.LpProblem("h", pulp.LpMinimize)
    z = {t: pulp.LpVariable("z%d" % i, cat="Binary") for i, t in enumerate(items)}
    prob += pulp.lpSum(z.values())
    for p, e in E.items():
        prob += pulp.lpSum(items[t][p] * z[t] for t in items) >= e
    if cap is not None:
        prob += pulp.lpSum(z.values()) <= cap
    st = prob.solve(pulp.PULP_CBC_CMD(msg=0))
    return pulp.LpStatus[st], (round(pulp.value(prob.objective)) if pulp.LpStatus[st] == "Optimal" else None), \
        sorted(t for t in items if z[t].value() and z[t].value() > 0.5)


st, opt, B = solve()
print("ILP: status", st, "optimum", opt)
st2, _, _ = solve(cap=opt - 1)
print("ILP with |B| <= %d: %s" % (opt - 1, st2))
h, Bdp = h_window(A, x)
print("DP h =", h)
print("cover (DP):")
for b in Bdp:
    rel = {p: min(vp(b, p), E[p]) for p in E if b % p == 0}
    print("  %d = x+%d  capped contribution %s" % (b, b - x, rel))
print("demands", dict(sorted(E.items())))
