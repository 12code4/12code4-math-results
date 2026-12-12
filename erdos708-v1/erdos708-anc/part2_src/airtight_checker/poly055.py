# exact: at M0 = ceil(11 n^2/20), last n failing HSL / Ch on [2, 100000]
from math import ceil
def M0(n): return -((-11*n*n)//20)
lastH=lastC=0
for n in range(2,100001):
    M=M0(n)
    if not (M**3>=2*n*(2*n-1)**4 and M**2>=8*n*(2*n-1)**2): lastH=n
    if not (M**3>=(2*n)**3*(2*n-1)**2): lastC=n
print("HSL last fail",lastH,"Ch last fail",lastC)
