import sys
sys.path.insert(0, '.')
from ref_gs import thresh, H, isprime
def parse_theirs(fn):
    D = {}; L = None
    for line in open(fn):
        t = line.split()
        if t[0] == 'M': L = int(t[1]); D[L] = {'G': list(map(int, t[3:])), 'H': [], 'k': int(t[2])}; assert len(D[L]['G']) == D[L]['k']
        elif t[0] == 'P': D[L]['P'] = list(map(int, t[2:]))
        elif t[0] == 'H': D[L]['H'].append(list(map(int, t[2:])))
    return D
def parse_mine(fn):
    D = {}
    for line in open(fn):
        t = line.split()
        if t[0] == 'G': L = int(t[1]); D[L] = {'G': list(map(int, t[3:])), 'T': {}}
        else: D[L]['T'][int(t[1])] = list(map(int, t[2:]))
    return D
th = parse_theirs(sys.argv[1]); me = parse_mine(sys.argv[2])
print("M sets equal:", sorted(th) == sorted(me), len(th), len(me))
bad = 0; hcmp = 0
for L in me:
    if th[L]['G'] != me[L]['G']: print("GS differs at", L); bad += 1
    for p, Hl in zip(th[L]['P'], th[L]['H']):
        mine = me[L]['T'].get(p, [0])
        # compare on common range, and check theirs beyond mine using own H
        for e, h in enumerate(Hl):
            if e < len(mine): ok = (mine[e] == h)
            else: ok = (H(p, e, L) == h)
            hcmp += 1
            if not ok: print("H differs", L, p, e, h); bad += 1
        if len(Hl) < len(mine): print("their Emax smaller than mine", L, p, len(Hl), len(mine)); bad += 1
print("H entries compared", hcmp, "problems", bad)
# Lemma GS sanity: t(d) <= max(d, r(r+1)(r+2)) for d <= 3*LMAX
r = 16; LMAX = r*(r+1)*(r+2)
viol = [d for d in range(2, 3*LMAX) if thresh(d, r) > max(d, LMAX)]
print("Lemma GS violations d<3*LMAX:", viol[:5])
# primes in GS?  max prime factor in any GS
print("max prime factor in any GS:", max(max(p for p in range(2, d+1) if d % p == 0 and isprime(p)) for L in me for d in me[L]['G']))
