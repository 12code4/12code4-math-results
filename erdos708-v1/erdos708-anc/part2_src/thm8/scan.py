import side8,sys
for n in [500,800,1000,1200,1500,1700,2000,2500,3000,4000,5000]:
    c,bad=side8.side8(n,True); print(n,all(c.values()),bad,flush=True)
