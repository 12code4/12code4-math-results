import itertools, re, sys
from lat import reduce
def theta(B, R=7):
    cnt=[0]*(R+1)
    for x in range(-R,R+1):
        for y in range(-R+abs(x),R-abs(x)+1):
            r=R-abs(x)-abs(y)
            for z in range(-r,r+1):
                if (x,y,z)!=(0,0,0) and reduce(B,(x,y,z))==(0,0,0):
                    cnt[abs(x)+abs(y)+abs(z)]+=1
    return cnt[3:]
if __name__=="__main__":
    for line in open(sys.argv[1]):
        m=re.match(r"(\d+) W in \[(\S+), (\S+)\] pk \S+ (.*) use (.*)",line.strip())
        if not m: continue
        B=eval(m.group(5)); print(m.group(1), m.group(3), theta(B))
