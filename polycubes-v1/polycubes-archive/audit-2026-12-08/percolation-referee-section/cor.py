from flint import arb, ctx
ctx.prec=200
E=arb(1).exp()
def f(r): return ((1+r)*(1+r).log() - r*r.log()).exp()
def g(p): return 1/(p*((1-p)*(1-p).log()/p).exp())   # 1/(p(1-p)^{(1-p)/p})
worst=None; fails=[]
for d in range(2,5001):
    r=arb(2*d)-arb(7)/2+arb(8)/(5*d)
    L=(2*d-3)*E+3*E/(2*d)
    diff=f(r)-L
    if not (diff>0): fails.append(d)
    m=diff*d
    if worst is None or (m.mid()<worst[1].mid()): worst=(d,m)
    if d<=6 or d in (11,12,40,1000,5000): print(d, 'f(r_d)-L_d=',diff.str(8), ' r_d/d=', (r/d).str(6))
print('fails',fails,'min d*(f-L) at',worst[0],worst[1].str(6))
for lam,pp in [('9.2620','0.25513'),('14.3944','0.17231'),('19.6531','0.12927'),('9.3835','0.2522'),('9.006','0.26138')]:
    p=arb(pp); L=arb(lam)
    v=g(p); vf=f((1-p)/p)
    # also find root p* with g(p*)=lam by bisection
    lo,hi=0.05,0.5
    for _ in range(80):
        mid=(lo+hi)/2
        if g(arb(mid))>L: lo=mid
        else: hi=mid
    print('lam',lam,'p',pp,'g(p)=',v.str(10),'f(r(p))=',vf.str(10),'g(p)>lam:', v>L, ' exact threshold p* ~', lo)
