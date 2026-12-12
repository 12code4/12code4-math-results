"""Fresh referee: rigorous bound for M3 = 26^3 max_{|z|=1/26} |f(z) - 1 + 3z - 53/24 z^2| (Arb via python-flint).
Each arc: |g(z)| <= |g(c)| + sup_{box}|g'| * rho, g' from a length-2 acb_series on a box covering the arc.
Lower half by conjugate symmetry (f has rational coefficients)."""
import sys
from flint import acb, arb, acb_series, ctx
ctx.prec = 128

def f_of(s, one):
    W = s + 4.5*s*s if False else s + (s*s)*acb(9)/2
    q = one + s + (s*s)*acb(7)/2 - (s*s*s)*10
    m = (one/(s*2)) - one
    Q = one + W*2 + q*W*W
    L = q.log()
    y = q*W/(one + q*W); pi1 = (W*2 + q*W*W*2)/Q; pi2 = q*W*W*2/Q
    D1 = y + m*pi1; D2 = -(y*y) + m*(pi2 - pi1*pi1)
    D3 = y*y*y*2 + m*(pi1*pi1*pi1*2 - pi1*pi2*3)
    D4 = -(y*y*y*y)*6 + m*(pi1*pi1*pi2*12 - pi2*pi2*3 - pi1*pi1*pi1*pi1*6)
    R2 = D2 + D1*D1; R3 = D3 + D1*D2*3 + D1*D1*D1
    R4 = D4 + D1*D3*4 + D2*D2*3 + D1*D1*D2*6 + D1*D1*D1*D1
    corr = one - L*R2/2 + L*L*(R4 + R3*4 + R2*2)/8
    return ((one + q*W).log() + m*Q.log() - one).exp()*corr/(q*(one + s*acb(9)/2))

def g_of(s, one):
    return f_of(s, one) - one + s*3 - s*s*acb(53)/24

def run(N):
    r = arb(1)/26
    pi = arb.pi()
    best_up = arb(0); best_lo = arb(0); argmax = None
    for k in range(N):
        th0 = pi*k/N; th1 = pi*(k+1)/N; thc = (th0 + th1)/2
        c = acb(r*thc.cos(), r*thc.sin())
        rho = r*(pi/N)/2 * arb(1.0001)       # >= 2 r sin(dtheta/4)
        gc = abs(g_of(c, acb(1)))
        box = acb(arb(c.real.mid(), (rho + c.real.rad())), arb(c.imag.mid(), (rho + c.imag.rad())))
        ctx.cap = 2
        ser = g_of(acb_series([box, 1]), acb_series([1]))
        gp = abs(ser.coeffs()[1])
        up = (gc + gp*rho*arb(2).sqrt())*26**3      # box half-diagonal <= sqrt(2) rho
        if up.upper() > best_up.upper(): best_up = arb(up.upper())
        if (gc*26**3).lower() > best_lo.lower(): best_lo = arb((gc*26**3).lower()); argmax = float(thc.mid())
    return best_lo, best_up, argmax

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
    lo, up, th = run(N)
    print(f"N={N} arcs on upper half circle: {lo.mid().str(10,radius=False)} <= M3 <= {up.mid().str(10,radius=False)} (argmax theta ~ {th:.4f}); M3 <= 15: {bool(up < 15)}")
