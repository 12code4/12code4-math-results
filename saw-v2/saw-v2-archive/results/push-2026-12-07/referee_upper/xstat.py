import sys, numpy as np
f=open(sys.argv[1],'rb'); nr=np.frombuffer(f.read(8),dtype='<u8')[0]
x=np.fromfile(f,dtype='<u8'); print(nr, x.size, x.min(), x.max(), (x==0).sum(), x.max()/2**40, int(x.argmax()), int(x.argmin()))
print("x[0]",x[0]); print("count x==1:", (x==1).sum())
c=open(sys.argv[2],'rb'); nt=np.frombuffer(c.read(8),dtype='<u8')[0]; b=np.fromfile(c,dtype=np.uint8)
print("nt",nt,"bytes",b.size,(int(nt)+3)//4)
m=np.stack([(b>>(2*k))&3 for k in range(4)],axis=1).ravel()[:int(nt)]
print("mode counts", np.bincount(m,minlength=4))
