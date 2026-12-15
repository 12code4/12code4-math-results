# Check the extension: for 539 <= M <= 1209, every composite x in (M/10, M] whose primes >= 11 are all < sqrt(10M)
# is s*b with s 7-smooth, b = product of at most two primes >= 11 (all of them band: > sigma), and s <= 9 if two.
from nt import factor
bad=0; cnt=0
for M in range(539,1210):
    for x in range(M//10+1,M+1):
        f=factor(x)
        if sum(f.values())<2: continue
        big=[p for p,e in f.items() for _ in range(e) if p>=11]
        if any(p*p>=10*M for p in big): continue
        cnt+=1
        if any(10*p*p<=M for p in big): bad+=1; print("not band",M,x)   # p <= sigma
        if len(big)>2: bad+=1; print("three",M,x)
        if len(big)==2 and x//(big[0]*big[1])>9: bad+=1; print("s>9",M,x)
print("checked",cnt,"bad",bad)
