# density of integers c with no divisor in [q/2,q): exact count on [1,X]
import sys
X=2*10**6
for q in (5,7,11,13,17,23,31,47,61,97,127,251,509,1021,2039,4093):
    bad=bytearray(X+1)
    lo=-(-q//2)  # ceil(q/2)
    for d in range(lo,q):
        bad[d::d]=b'\x01'*len(range(d,X+1,d))
    print(q,"theta=%.4f"%(1-sum(bad)/X))
# E-P toy: D=(z/2,z], L=2z
z=6000
def S(Y):
    h=bytearray(Y+1)
    for d in range(z//2+1,z+1):
        h[d::d]=b'\x01'*len(range(d,Y+1,d))
    return sum(h)
print("toy z",z,"S(2z)",S(2*z),"1+2S(z)",1+2*S(z))
