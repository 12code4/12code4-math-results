import sys, struct
def load(p):
    b=open(p,'rb').read(); ns=struct.unpack_from('<Q',b,0)[0]; o=8; rows=[]
    for q in range(ns):
        nl=struct.unpack_from('<I',b,o)[0]; o+=4; r=[]
        for j in range(nl):
            a,bb,c,m=struct.unpack_from('<4I',b,o); o+=16; r.append((a,bb,c,m))
        rows.append(r)
    return rows
rows=load(sys.argv[1]); ns=len(rows)
cls=[0]*ns; nc=1
while True:
    sig={}; new=[0]*ns
    for q in range(ns):
        agg={}
        for a,b,c,m in rows[q]:
            t=(cls[a],cls[b],cls[c]); agg[t]=agg.get(t,0)+m
        s=(cls[q],tuple(sorted(agg.items())))
        new[q]=sig.setdefault(s,len(sig))
    if len(sig)==nc: break
    cls,nc=new,len(sig)
print(sys.argv[1],"states",ns,"bisimulation classes",nc, "ratio %.3f"%(ns/nc))
