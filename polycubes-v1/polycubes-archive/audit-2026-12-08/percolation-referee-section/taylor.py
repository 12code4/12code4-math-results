import sympy as sp
s=sp.symbols('s',positive=True)
def series_Phi(C,beta,order=5):
    p = s/(1-sp.Rational(5,2)*s+2*C*s**2)
    q = 1+s+beta*s**2
    a = 1-p+p/q
    eps = 1-a
    c1 = 1/eps+1/(2-eps)
    alpha = q-1+c1
    L = sp.log(q)
    mu = -sp.log(a)/L
    # log Phi = log(p*alpha*mu/(1+mu)) + (1/s-2)*log q + (1/mu)*log(alpha/(c1*(1+mu)))
    X = sp.log(1+(q-1)/c1) - sp.log(1+mu)
    lP = sp.log(p*alpha*mu/(1+mu)) + (1/s-2)*L + X/mu
    ser = sp.series(lP, s, 0, order).removeO()
    ser = sp.expand(sp.simplify(ser))
    Ph = sp.series(sp.exp(ser), s, 0, order).removeO()
    return sp.expand(ser), sp.expand(Ph)
for C,b in [(sp.Rational(9,5),2),(sp.Rational(6,5),sp.Rational(5,2))]:
    lser,ser=series_Phi(C,b,4)
    print(C,b,'logPhi:',lser)
    print('  Phi:',[ser.coeff(s,i) for i in range(4)])
C,b=sp.symbols('C beta')
lser,ser=series_Phi(C,b,3)
print('general s^2 coeff:',sp.factor(sp.expand(ser.coeff(s,2))), sp.expand(ser.coeff(s,2)), 'const', ser.coeff(s,0), 's1', ser.coeff(s,1))
