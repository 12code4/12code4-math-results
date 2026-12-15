# minimal number theory: smallest-prime-factor sieve
N_SIEVE=1_000_000
spf=list(range(N_SIEVE+1))
i=2
while i*i<=N_SIEVE:
    if spf[i]==i:
        for j in range(i*i,N_SIEVE+1,i):
            if spf[j]==j: spf[j]=i
    i+=1
def isprime(n): return n>=2 and spf[n]==n if n<=N_SIEVE else _isp(n)
def _isp(n):
    if n<2: return False
    d=2
    while d*d<=n:
        if n%d==0: return False
        d+=1
    return True
def factor(n):
    f={}
    while n>1:
        if n<=N_SIEVE: p=spf[n]
        else:
            p=next((d for d in range(2,int(n**0.5)+2) if n%d==0), n)
        f[p]=f.get(p,0)+1; n//=p
    return f
