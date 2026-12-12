import sys; sys.path.insert(0,'..'); sys.path.insert(0,'../shared')
import sys, random, time
import padv
from hyb import hscore
padv.score=hscore
from padv import main
a=sys.argv; main(int(a[1]),float(a[2]),float(a[3]),int(a[4]),int(a[5]),int(a[6]))
