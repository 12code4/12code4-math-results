# Independent check (pure Python, dict DP over edges) of Eulerian-orientation
# counts of the 4D quotient graphs G(Gamma) used in lemmaC.py.
import sys
from collections import defaultdict
sys.path.insert(0,'.')
from lemmaC import graph
def count(n,E,k=4):
    last={}
    for i,(u,v) in enumerate(E): last[u]=i; last[v]=i
    st=defaultdict(int); st[()]=1; active=[]   # state: in-degrees of active vertices, deg-so-far tracked separately
    seen=defaultdict(int); remaining={v:sum(1 for e in E if v in e) for v in range(n)}
    st={tuple():1}; act=[]
    for i,(u,v) in enumerate(E):
        for w in (u,v):
            if w not in act: act.append(w); st={s+(0,):c for s,c in st.items()}
        iu,iv=act.index(u),act.index(v); remaining[u]-=1; remaining[v]-=1
        new=defaultdict(int)
        for s,c in st.items():
            for head in (iu,iv):
                t=list(s); t[head]+=1
                if t[head]<=k: new[tuple(t)]+=c
        st=new
        for w in (u,v):
            if remaining[w]==0 and w in act:
                j=act.index(w); act.pop(j)
                st2=defaultdict(int)
                for s,c in st.items():
                    if s[j]==k: st2[s[:j]+s[j+1:]]+=c
                st=st2
        # prune: vertex needs k in-edges, can get at most remaining more
        st={s:c for s,c in st.items() if all(s[j]+remaining[act[j]]>=k for j in range(len(act)))}
    return st.get((),0)
for B in [((3,0,0,0),(0,3,0,0),(1,1,1,0),(1,2,0,1)), ((5,0,0,0),(2,1,0,0),(1,0,2,0),(2,0,1,1)), ((11,0,0,0),(2,1,0,0),(3,0,1,0),(4,0,0,1))]:
    n,E=graph(B); print(n, count(n,E), flush=True)
