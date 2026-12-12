import mpmath as mp
mp.mp.dps=40
def Phi(s,C,beta):
    p = s/(1-mp.mpf(5)/2*s+2*C*s**2)
    q = 1+s+beta*s**2
    a = 1-p+p/q
    eps = p*(1-1/q)
    c1 = 1/eps+1/(2-eps)
    alpha = q-1+c1
    mu = mp.log(1/a)/mp.log(q)
    X = mp.log(1+(q-1)/c1)-mp.log(1+mu)
    return p*alpha*mu/(1+mu)*mp.exp((1/s-2)*mp.log(q) + X/mu), q, eps, mu/s
for C,b,P2,Mst in [(mp.mpf(9)/5,2,-mp.mpf(71)/60,5.24),(mp.mpf(6)/5,mp.mpf(5)/2,-mp.mpf(13)/120,7.28)]:
    r=mp.mpf(1)/40; N=20000; best=0; arg=None; qmin=9; nu=[9,0]; em=0
    for k in range(N):
        t=2*mp.pi*k/N; s=r*mp.expj(t)
        F,q,eps,nuv=Phi(s,C,b)
        v=abs(F-1-P2*s**2)/r**3
        if v>best: best,arg=v,t
        qmin=min(qmin,abs(q)); nu=[min(nu[0],abs(nuv)),max(nu[1],abs(nuv))]; em=max(em,abs(eps))
    # also check real s check of -P2/M
    print('C',C,'beta',b,'sample max',mp.nstr(best,6),'at angle',mp.nstr(arg,4),'stated',Mst,'|q|min',mp.nstr(qmin,5),'|nu| range',[mp.nstr(x,4) for x in nu],'max|eps|',mp.nstr(em,4))
    for M in [Mst,best]:
        smax=min(r,-P2/M); print('   M=',mp.nstr(M,6),' -P2/M=',mp.nstr(-P2/M,6),' => d >=', mp.ceil(1/(2*smax)), '(1/(2s) =',mp.nstr(1/(2*smax),6),')')
