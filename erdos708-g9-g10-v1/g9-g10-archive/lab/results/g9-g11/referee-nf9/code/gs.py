# Independent: per d, least M from which d is W'-packable at (u,2) (relative to L=M); GS(M;u) = {d<=M : t(d) > M}.
import sys
from nt import factor as factorint, isprime
def t_of(d,u):
    if d==1 or isprime(d): return 0
    f=factorint(d)
    if sum(f.values())==2: return 0          # two free primes
    best=(u+1)*d                              # one composite piece
    for p in f:                               # composite piece d/p + free prime p
        q=d//p
        best=min(best, 0 if (q==1 or isprime(q)) else (u+1)*q)
    # two composite pieces q1>=q2, q1*q2=d: floor(M/q1)>=u+1, floor(M/q2)>=u+2
    q2=2
    while q2*q2<=d:
        if d%q2==0:
            q1=d//q2
            if not isprime(q1) and not isprime(q2):
                best=min(best, max((u+1)*q1,(u+2)*q2))
        q2+=1
    return best
N=int(sys.argv[1])
for u in (8,9,10):
    t=[0]*(N+1)
    for d in range(2,N+1): t[d]=t_of(d,u)
    # last M <= N with some d <= M, t(d) > M
    bad=[]; 
    # GS(M;u) nonempty iff exists d<=M<t(d)
    last=None; cnt={}
    import bisect
    mx=0
    for M in range(2,N+1):
        mx_d=[d for d in range(2,M+1) if t[d]>M] if M<700 else None
        if mx_d: last=M; lastset=mx_d
    # for M>=700 check directly: any d with d<=M<t(d)?
    viol=[(d,t[d]) for d in range(2,N+1) if t[d]>max(d,700)]
    print("u",u,"last M (<700) with GS nonempty:",last,"GS there:",lastset,"; any d with t(d)>M for some M>=700:",viol[:5])
    for M in (538,539,540,560,1209,1210,25599):
        if M<=N: print("  M",M,"GS:",[d for d in range(2,M+1) if t[d]>M])
