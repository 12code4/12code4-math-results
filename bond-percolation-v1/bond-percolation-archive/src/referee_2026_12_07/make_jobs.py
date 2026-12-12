# job files for every certificate of the draft and its controls (parameters typed from main.tex; the
# (4,6,12) upper-bound core and piece laws read from the data archive results/m3_4612/cert_F_core_7079776.json)
from gadgets import *
import json, os
F=Fr
D='/tmp/rt/jobs'; os.makedirs(D,exist_ok=True)
LOW=(F(465814580301,5*10**11),F(2801,3200),F(1943,3200),F(901,6400))
UP=(F(415568453837,5*10**11),F(27061,32000),F(43091,64000),F(31667,10**5))
E7=F(1,10**7)
jobs=[]
def j488(name,k,l,p,par):
    nv,bd,g=region488(k,l,unit488_lattice(p)); write_job(f'{D}/{name}_P.txt',nv,bd,g,{'p':str(p)})
def j488ref(name,k,l,par):
    nv,bd,g=region488(k,l,unit488_ref(*par)); write_job(f'{D}/{name}_Q.txt',nv,bd,g,{'par':[str(x) for x in par]})
j488ref('488B3x3low',3,3,LOW); j488('488B3x3low',3,3,F(6542313,10**7),LOW); j488('488B3x3lowCTRL',3,3,F(6542313,10**7)+E7,LOW)
j488ref('488B4x3low',4,3,LOW); j488('488B4x3low',4,3,F(102229,156250),LOW); j488('488B4x3lowCTRL',4,3,F(102229,156250)+E7,LOW)
j488ref('488B4x3up',4,3,UP); j488('488B4x3up',4,3,F(6849781,10**7),UP); j488('488B4x3upCTRL',4,3,F(6849781,10**7)-E7,UP)
# (4,6,12)
geo=Geo4612()
h1,h2,b=F(666816407,10**9),F(694316407,10**9),F(691907698507,10**12)
lp=(F(386453,500000),F(102163,10**6),F(1043,20000),F(1043,20000))
bd,g=regionF(geo,False,core=lambda a: A_unit_law(geo,a,h1,h2,b),piece=lp); write_job(f'{D}/4612low_Q.txt',len(geo.pos),bd,g,{})
for nm,p in (('4612low',F(6830313,10**7)),('4612lowCTRL',F(6830313,10**7)+E7)):
    bd2,g=regionF(geo,True,p=p); assert bd2==bd; write_job(f'{D}/{nm}_P.txt',len(geo.pos),bd,g,{})
d=json.load(open('../../results/m3_4612/cert_F_core_7079776.json'))
xs=[F(n_,d['x_den']) for n_ in d['x_num']]; piece=[F(s) for s in d['piece']]
assert F(d['p'])==F(221243,312500)
for o in 'AB':
    bd2,g=regionF(geo,False,core=lambda a: core_free_law(geo,a,d['parts'],xs,d['tips_xy']),piece=piece,orient=o)
    assert bd2==bd; write_job(f'{D}/4612up{o}_Q.txt',len(geo.pos),bd,g,{})
for nm,p in (('4612up',F(221243,312500)),('4612upCTRL',F(221243,312500)-E7)):
    bd2,g=regionF(geo,True,p=p); write_job(f'{D}/{nm}_P.txt',len(geo.pos),bd,g,{})
print(sorted(os.listdir(D)))
