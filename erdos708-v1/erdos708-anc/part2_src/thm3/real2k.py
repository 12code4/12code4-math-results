import sys
sys.setrecursionlimit(100000)
def kuhn(adj):
    match={}
    def aug(u,seen):
        for t in adj[u]:
            if t in seen: continue
            seen.add(t)
            if t not in match or aug(match[t],seen): match[t]=u; return True
        return False
    m=0
    for u in sorted(range(len(adj)),key=lambda u:len(adj[u])):
        if aug(u,set()): m+=1
    return m
def mult(p,X,M): return list(range((X//p+1)*p,X+M+1,p))
