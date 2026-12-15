# Independent exact-h tests of the tools NF9 rests on: ZK (shared-part form), peel with |T|=1,2,3.
import random, itertools, sys
from exact_h import h, rshared
from kappa import kappa
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
N=int(sys.argv[2]) if len(sys.argv)>2 else 2000
viol=0; tests=0; tight=0
memo={}
def H(S,I0,L):
    key=(tuple(sorted(S)),I0,L)
    if key not in memo: memo[key]=h(S,range(I0+1,I0+L+1))
    return memo[key]
for trial in range(N):
    n=random.randint(3,6); top=random.choice([20,30,40,60])
    S=sorted(random.sample(range(2,top+1),n)); M=max(S)
    L=M if random.random()<0.8 else M+random.randint(1,10)
    x=random.choice([0,random.randint(0,50),random.randint(0,10**6)])
    hS=H(S,x,L)
    for a in S:
        Sp=[b for b in S if b!=a]; hp=H(Sp,x,L)
        bound=hp+max(1,kappa(rshared(S,a),hp,L,3))
        tests+=1
        if hS>bound: viol+=1; print("ZK VIOL",S,a,x,L,hS,bound)
        if hS==bound: tight+=1
    for k in (1,2):
        for T in itertools.combinations(S,k):
            if len(T)==len(S): continue
            R=[b for b in S if b not in T]; hr=H(R,x,L)
            G=1
            for t in T: G*=t
            kk=kappa(G,hr,L,3)
            if kk<=3:
                tests+=1
                if hS>hr+kk: viol+=1; print("PEEL VIOL",S,T,x,L,hS,hr,kk)
                if hS==hr+kk: tight+=1
print("tests",tests,"violations",viol,"tight",tight)
