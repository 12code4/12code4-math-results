import numpy as np, math, sys
def coefs(d,q):
    rows=[];ks=[]
    for k in range(1,2*d):
        for P in range(0,d):
            s=k-1-2*P
            if s<0 or P+s>d-1: continue
            c=np.array([1.0,q])
            for _ in range(P): c=np.convolve(c,[1,2,q])
            for _ in range(s): c=np.convolve(c,[1,1])
            r=np.zeros(2*d); r[:len(c)]=c; rows.append(r); ks.append(k)
    return np.array(rows), np.array(ks)
def feasible(d,x,q,M,ks,it=20000):
    j=np.arange(2*d); qb=q**(-j*(j-1)/2.0); qk=q**(-ks.astype(float))
    B=x
    for _ in range(it):
        W=B*q**(2*d-2)
        Bn=x*np.max((M@(W**j*qb))*qk)
        if Bn>1e8 or not np.isfinite(Bn): return False,B
        if abs(Bn-B)<1e-14*B: return True,B
        B=Bn
    return False,B
def best_x(d,q):
    M,ks=coefs(d,q)
    lo,hi=0.0,1.0
    for _ in range(60):
        m=(lo+hi)/2
        if feasible(d,m,q,M,ks)[0]: lo=m
        else: hi=m
    return lo
def best(d):
    f=lambda t: 1/best_x(d,1+t/(2*d))
    a,b=0.05,4.0; g=(5**.5-1)/2
    c,dd=b-g*(b-a),a+g*(b-a); fc,fd=f(c),f(dd)
    for _ in range(30):
        if fc<fd: b,dd,fd=dd,c,fc; c=b-g*(b-a); fc=f(c)
        else: a,c,fc=c,dd,fd; dd=a+g*(b-a); fd=f(dd)
    t=(a+b)/2
    return f(t),1+t/(2*d)
for d in ([] if sys.argv[1]=="diag" else [int(a) for a in sys.argv[1:]]):
    g,q=best(d)
    e=math.e
    print(d, f"{g:.6f}", f"q={q:.6f}", f"(g-(2d-3)e)*d={(g-(2*d-3)*e)*d:.4f}", f"BS={(2*d-2)*e+1/(2*d-2):.4f}", f"GP-lead={(2*d-2.5)*e:.4f}",flush=True)

def diag(d):
    g,q=best(d); x=1/g
    M,ks=coefs(d,q); ok,B=feasible(d,x*(1-1e-9),q,M,ks)
    j=np.arange(2*d); W=B*q**(2*d-2)
    vals=(M@(W**j*q**(-j*(j-1)/2.0)))*q**(-ks.astype(float))*x/B
    # list cases
    cs=[]
    for k in range(1,2*d):
        for P in range(0,d):
            s=k-1-2*P
            if s<0 or P+s>d-1: continue
            cs.append((k,P))
    order=np.argsort(-vals)[:4]
    print("d",d,"g",round(g,5),"t=(q-1)N",round((q-1)*2*d,4),"W*N",round(W*2*d,4),"top cases",[(cs[i],round(vals[i],6)) for i in order])
if sys.argv[1]=="diag":
    for d in [int(a) for a in sys.argv[2:]]: diag(d)
