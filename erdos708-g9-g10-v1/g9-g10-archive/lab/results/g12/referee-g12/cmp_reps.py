import sys
from collections import Counter
PR = [2,3,5,7,11,13]
sys.path.insert(0, '.')
from ref_gs import isprime
GS = {}
for l in open('my_prep_n12_r16.txt'):
    t = l.split()
    if t[0] == 'G': GS[int(t[1])] = set(map(int, t[3:]))
def ev(A):
    e = [0]*6
    for a in A:
        x = a
        for j,p in enumerate(PR):
            while x % p == 0: x//=p; e[j]+=1
        assert x == 1, ("prime > 13 in", a)
    return tuple(e)
def load_sets(fn):
    out = []
    for l in open(fn):
        A = list(map(int, l.split()))
        out.append(A)
    return out
probs = 0
# rep file
rep = load_sets('../rep_n12_r16.txt')
repP = set()
for A in rep:
    M = A[-1]
    if not (len(A) == 12 and len(set(A)) == 12 and A == sorted(A) and max(A) == M and M in GS and set(A) <= GS[M]): print("bad rep set", A); probs += 1
    repP.add((M,) + ev(A))
myrep = set(tuple(map(int, l.split())) for l in open('my_rep.txt'))
print("rep: theirs", len(rep), "distinct pairs", len(repP), "mine", len(myrep), "equal", repP == myrep)
anti = load_sets('../anti_n12_r16.txt')
antiP = []
for A in anti:
    M = A[-1]
    if not (len(A) == 12 and len(set(A)) == 12 and max(A) == M and M in GS and set(A) <= GS[M]): print("bad anti set", A); probs += 1
    antiP.append((M,) + ev(A))
myanti = set(tuple(map(int, l.split('|')[0].split())) for l in open('my_anti.txt'))
print("anti: theirs", len(anti), "distinct", len(set(antiP)), "mine", len(myanti), "equal", set(antiP) == myanti)
print("anti subset of rep:", set(antiP) <= repP)
# D file line-by-line
nD = 0
for i, (l, A) in enumerate(zip(open('../D_anti_n12_r16.txt'), anti)):
    head, tail = l.split('#')
    t = head.split()
    assert t[0] == 'D'
    M = int(t[1]); pe = list(map(int, t[2:]))
    d = dict(zip(pe[0::2], pe[1::2]))
    S = list(map(int, tail.split()))
    e = ev(A)
    want = {p: e[j] for j, p in enumerate(PR) if e[j]}
    if not (S == A and M == max(A) and d == want and len(pe) % 2 == 0 and all(isprime(p) for p in d)):
        print("D mismatch line", i+1, l.strip(), A); probs += 1
    nD += 1
print("D lines checked", nD, "of", len(anti))
# w2 output: every D line has an OK line in the same order with same demand
w2 = [l for l in open('../w2_n12_T18.txt') if l.startswith('D ')]
okc = 0
for i, (l, dl) in enumerate(zip(w2, open('../D_anti_n12_r16.txt'))):
    a = l.split(); b = dl.split('#')[0].split()
    # w2 prints primes in input order with exponents
    if a[:len(b)] != b or a[len(b)] != 'OK': print("w2 mismatch", i+1, l.strip(), dl.strip()); probs += 1
    else: okc += 1
print("w2 lines", len(w2), "OK matching", okc)
print("problems", probs)
