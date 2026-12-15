# Make an integer certificate vector from a power-iteration vector, then
# check it with program A (directed rounding) and program B (exact).
import sys, numpy as np, subprocess, os
tag=sys.argv[1]; cap=sys.argv[2] if len(sys.argv)>2 else str(1<<29)
v=np.fromfile(f'vecs/{tag}.bin',dtype=np.float64)
V=np.maximum(1.0, np.rint(v*2.0**62))          # integers < 2^63, exact doubles
assert np.all(V==np.floor(V)) and V.max()<2.0**63
os.makedirs('cert',exist_ok=True)
V.astype(np.float64).tofile(f'cert/{tag}.f64')
V.astype(np.uint64).astype('<u8').tofile(f'cert/{tag}.u64')
env=dict(os.environ,CAP=cap)
prog,gf=(('./ice_tm2_c',f'plans/{tag}.g2') if os.path.exists(f'plans/{tag}.g2') else ('./ice_tm_c',f'plans/{tag}.g'))
a=subprocess.run([prog,gf,'0',f'cert/{tag}.f64','certify'],capture_output=True,text=True,env=env)
open(f'cert/{tag}.A.txt','w').write(a.stdout+a.stderr)
n=int(open(gf).readline().split()[0])
mx=max(float(l.split('maxratio_up=')[1].split()[0]) for l in a.stdout.splitlines() if l.startswith('CERT'))
print(tag,'progA (FE_UPWARD) max ratio',mx,' W <=',mx**(1/n))
PB='../math-lab/problems/ice-4d/check/progB'
b=subprocess.run([f'{PB}/progB',f'plans/{tag}.txt',f'cert/{tag}.u64',f'cert/{tag}.raw.txt'],capture_output=True,text=True)
open(f'cert/{tag}.B.log','w').write(b.stdout+b.stderr)
c=subprocess.run(['python3',f'{PB}/finalize.py',f'cert/{tag}.raw.txt'],capture_output=True,text=True)
open(f'cert/{tag}.final.txt','w').write(c.stdout+c.stderr)
print(c.stdout[-1500:], c.stderr[-500:])
