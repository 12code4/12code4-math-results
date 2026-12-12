import collections, sys
cnt=collections.Counter(); cntB=collections.Counter()
for l in open('work090.tsv'):
    n,M,m=map(int,l.split()); cnt[n]+=1
    if m&32: cntB[n]+=1
tim=collections.defaultdict(list)
for l in open(sys.argv[1]):
    p=l.rstrip('\n').split('\t'); n=int(p[0]); m=int(p[2]); t=float(p[4]); tim[(n//50, bool(m&32))].append(t)
tot=0; cum=[]
for (b,B),ts in sorted(tim.items()):
    avg=sum(ts)/len(ts)
    N=sum((cntB[n] if B else cnt[n]-cntB[n]) for n in range(b*50,b*50+50))
    tot+=avg*N; cum.append((b*50,B,avg,N,avg*N,tot))
    print(b*50, 'B' if B else 'A', len(ts), '%.4f'%avg, N, '%.0f s'%(avg*N), 'cum %.0f'%tot)
print('total core-seconds %.0f = %.2f h'%(tot,tot/3600))
