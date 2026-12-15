# referee 13: own computation of the certain-kill table from notes section 5, by explicit enumeration
# of concrete stored-step patterns and concrete prefixes (axes/signs), compared with the checker's CK dump.
import sys, itertools
d=int(sys.argv[1]); R=[int(v) for v in sys.argv[2].split()]
RT=R[:2*d]; RS=R[2*d:]
def recency(steps):
    lst=[]
    for s in reversed(steps):
        if all((s>>1)!=(t>>1) for t in lst): lst.append(s)
    return lst
def rank(steps, z):
    i=len(steps); turn = i>=2 and (steps[-2]>>1)!=(steps[-1]>>1)
    lst=recency(steps); code=None
    for k,t in enumerate(lst):
        if (t>>1)==(z>>1):
            assert k>0 or z==t
            code = 0 if k==0 else (2*(k+1)-3 if z==t else 2*(k+1)-2); break
    if turn: return RT[2*d-1 if code is None else code]
    if code is None: return RS[2*d-1] if len(lst)>=2 else RS[2*d]
    return RS[code]
def code_of(lst,z):
    for k,t in enumerate(lst):
        if (t>>1)==(z>>1): return 0 if k==0 else (2*(k+1)-3 if z==t else 2*(k+1)-2)
    return 2*d-1
# canonical stored step patterns t_1..t_j: use axes 0..r-1, with the recency list of the stored steps
# giving all combinations; we generate stored strings of length j<=r+1 realising each (ctx, r).
out={}
def prefixes(seen_axes):
    """all extension histories: sequences of distinct unseen axes with signs (oldest first), lengths 0..d-r"""
    un=[a for a in range(d) if a not in seen_axes]
    for m in range(len(un)+1):
        for axs in itertools.permutations(un,m):
            for sg in itertools.product((0,1),repeat=m):
                yield [2*a+s for a,s in zip(axs,sg)]  # newest first
for r in range(1,d+1):
    # stored steps: a turn pattern e_{r-1},...,e_1,e_0 (all +), or straight with r=1, or straight ending
    stored_list=[]
    if r==1: stored_list.append(('J1',[0])); stored_list.append(('STR',[0,0]))
    if r>=2:
        st=[2*a for a in range(r-1,-1,-1)]   # t_1..t_j: axes r-1,...,0, last step on axis 0
        stored_list.append(('TURN',st)); stored_list.append(('STR',st+[0]))
    for ctx,st in stored_list:
        seen={s>>1 for s in st}; lst=recency(st)
        hists=[]
        for ext in prefixes(seen):
            pre=list(reversed(ext))  # oldest first
            if ctx=='J1':
                hists.append(pre+st)                    # straight-or-start if ext empty, else turn
                hists.append(pre+[st[0]]+st)            # straight: previous step = t_1
            else:
                hists.append(pre+st)
        dirs=[z for z in range(2*d) if z!=(st[-1]^1)]
        for x in dirs:
            for y in dirs:
                if y==x: continue
                xc,yc=code_of(lst,x),code_of(lst,y); UN=2*d-1
                rel=int(xc==UN and yc==UN and (x>>1)==(y>>1))
                cert=all(rank(h,x)<rank(h,y) for h in hists)
                key=({'J1':0,'TURN':1,'STR':2}[ctx],r,xc,yc,rel)
                if key in out and out[key]!=cert: print("INCONSISTENT orbit",key); 
                out[key]=cert
ck={}
for line in open(sys.argv[3]):
    c,r,x,y,rel,v=map(int,line.split()); ck[(c,r,x,y,rel)]=v
bad=0; n=0
for k,v in out.items():
    if k in ck:
        n+=1
        if ck[k]!=int(v): bad+=1; print("DIFF",k,"own",int(v),"checker",ck[k])
print(f"d={d}: own table entries {len(out)}, compared {n}, differences {bad}, certain {sum(out.values())}")
