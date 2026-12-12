import mpmath as mp
mp.mp.dps=60
def Phi(s,C,beta):
    p = s/(1-mp.mpf(5)/2*s+2*C*s**2)
    q = 1+s+beta*s**2
    a = 1-p+p/q
    eps = p*(1-1/q)
    c1 = 1/eps+1/(2-eps)
    alpha = q-1+c1
    mu = mp.log(1/a)/mp.log(q)
    return p*q**(1/s-2)*alpha*mu/(1+mu)*(alpha/(c1*(1+mu)))**(1/mu)
for C,b,lo in [(mp.mpf(9)/5,2,2),(mp.mpf(6)/5,mp.mpf(5)/2,28)]:
    worst=None; bad=[]
    for d in range(2,20001):
        s=mp.mpf(1)/(2*d)
        F=Phi(s,C,b)
        m=(1-F)/s**2
        if d>=lo:
            if worst is None or m<worst[1]: worst=(d,m)
        if F>=1: bad.append(d)
    print('C',C,'beta',b,'min margin over d>=%d:'%lo, worst[0], mp.nstr(worst[1],6), 'failing d:', bad[:40], len(bad))
for d in [2,3,27,28,29,200]:
    s=mp.mpf(1)/(2*d)
    print(d, mp.nstr(Phi(s,mp.mpf(9)/5,2),12), mp.nstr(Phi(s,mp.mpf(6)/5,mp.mpf(5)/2),12))
