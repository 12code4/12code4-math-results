import itertools, subprocess, sys, os, re
from multiprocessing import Pool
D=int(sys.argv[1]); mode=sys.argv[2]; K=int(sys.argv[3]); base_turn=sys.argv[4].split(); base_str=sys.argv[5].split()
cands_file=sys.argv[6] if len(sys.argv)>6 else None
items=2*(D-1)+1  # F2..Bd plus U/O
def growth(rs):
    env=dict(os.environ,KILLRD=rs,OMP_NUM_THREADS='1')
    out=subprocess.run(['/tmp/pk3d','zd',str(D),str(K)],env=env,capture_output=True,text=True).stdout
    m=re.search(r'= ([0-9.]+) \(rounded up\)',out); st=re.search(r'states (\d+)',out)
    return (float(m.group(1)),int(st.group(1)),rs)
def mk(perm,block):
    # perm: tuple giving rank (0..items-1) for F2,B2,...,Fd,Bd,U ; S gets 9
    r=['9']+[str(x) for x in perm]
    return r
if cands_file:
    rss=[l.rstrip("\n").split("\t")[2] for l in open(cands_file) if l.strip()]
else:
    rss=[]
    for perm in itertools.permutations(range(items)):
        r=['9']+[str(x) for x in perm]
        if mode=='turn': rs=' '.join(r+base_str)
        else: rs=' '.join(base_turn+r+['0'])
        rss.append(rs)
with Pool(4) as p: res=p.map(growth,rss,chunksize=8)
res.sort()
for g,s,rs in res: print(f"{g:.10f}\t{s}\t{rs}")
