# hall12: real-data guards for the new steps of Theorem 9 (M slightly below n^2). Exact integers.
# usage: g9chk.py n1,n2,.. nM KLO   (M in [n^2 - n^{3/2}/KLO, n^2), nM values of M per n)
import sys, random, math
from fractions import Fraction as F
sys.path.insert(0,'..'); sys.dont_write_bytecode=True
from gscore import gs_list
random.seed(12)
ns=[int(x) for x in sys.argv[1].split(',')]; nM=int(sys.argv[2]); KLO=F(sys.argv[3])
def cnt(p,x,M): return (x+M)//p - x//p
tests={}; fail={}
def chk(nm,c,info):
    tests[nm]=tests.get(nm,0)+1
    if not c:
        fail[nm]=fail.get(nm,0)+1
        if fail[nm]<=3: print("FAIL",nm,info,flush=True)
stat={}
for n in ns:
    Dl=math.isqrt(int(F(n**3)/(KLO*KLO))); lo=n*n-Dl
    Ms=sorted(set(lo+((n*n-lo)*j)//nM for j in range(nM)))
    for M in Ms:
        G=gs_list(M,2*n-2); tau=F(M,2*n)
        if not G: continue
        small=set(); big={}
        for a in G:
            b=next(d for d in range(1,a+1) if a%d==0 and d>tau); c=a//b
            if b<2*n:
                small.add(b)
                if c>tau: small.add(c)
            else:
                q=next(p for p in range(2,b+1) if b%p==0); s=b//q; big[b]=s
                chk('L>=s, s^2>=beta, s<=tau',M//b>=s and s*s>=b and s<=tau,(n,M,a))
        small=sorted(small); bigs=sorted(big)
        wins=[0,-1,-(M//2),-(M//3),random.randrange(10**9),random.randrange(10**12)]
        q=(2*M)//(2*n-1)
        for v in small:
            for b in bigs:
                chk('v !| beta',b%v!=0,(n,M,v,b))
        pairs=[(v,w) for i,v in enumerate(small) for w in small[i+1:]]
        if len(pairs)>300: pairs=random.sample(pairs,300)
        for (v,w) in pairs:
            L=v*w//math.gcd(v,w)
            for x in wins:
                U=cnt(v,x,M)+cnt(w,x,M)-cnt(L,x,M)
                if w%v==0: chk('chain U>=floor(M/v)>=q (w<=2n-1, w=2v)', U>=M//v and (w!=2*v or M//v>=q),(n,M,v,w,x))
                else: chk('nonchain U>=q-2',U>=q-2,(n,M,v,w,x))
            bs=bigs if len(bigs)<=10 else random.sample(bigs,10)
            for b in bs:
                for x in wins[:4]:
                    t0=x//b+1; t1=(x+M)//b; Lb=t1-t0+1
                    o2=sum(1 for t in range(t0,t1+1) if (b*t)%v and (b*t)%w)
                    o1=sum(1 for t in range(t0,t1+1) if (b*t)%v)
                    chk('two moduli: out>=(L-7)/6',6*o2>=Lb-7,(n,M,v,w,b,x))
                    chk('one modulus: out>=floor(L/2)',o1>=Lb//2,(n,M,v,b,x))
                    chk('L>=s',Lb>=big[b],(n,M,b,x))
                    # how far below n^2 the m=2 step is from closing at this n (diagnostic)
                    ea=n+1-q; stat['need ea+1 <= ceil((s-7)/6): holds']=stat.get('need ea+1 <= ceil((s-7)/6): holds',0)+(1 if -(-(big[b]-7)//6)>=ea+1 else 0)
                    stat['cases']=stat.get('cases',0)+1
print("tests:",dict(sorted(tests.items())))
print("failures:",fail if fail else 0)
print("diagnostic (small n: the theorem's condition is not expected to hold):",stat)
