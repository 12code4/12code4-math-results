import sys, gsfast, gscore, probe
def feas(n, M):
    r = 2*n-2; ps = gscore.primes_upto(r); return gscore.is_gs(M, M, r, ps)
for arg in sys.argv[1:]:
    n, f = arg.split(':'); n = int(n); f = float(f)
    M = int(f*n*n)
    while not feas(n, M): M += 1
    print(probe.probe(n, M), flush=True)
