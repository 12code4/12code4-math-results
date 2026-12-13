"""Run both independent checks (fast directed-rounding bounds + exact big-integer max) on every
../results/cert_k*_a*.npz and append one JSON line per file to results.jsonl."""
import glob, json, os, sys, time, platform
from fractions import Fraction as F
import numpy as np
from fastcheck import check_file
from exactref import exact_closed_form

done = set()
if os.path.exists('results.jsonl'):
    for line in open('results.jsonl'):
        r = json.loads(line); done.add((r['file'], r['sha256']))
files = sorted(glob.glob('../results/cert_k*_a*.npz'), key=lambda f: int(f.split('_k')[1].split('_')[0]))
for path in files:
    r = check_file(path)
    if (r['file'], r['sha256']) in done:
        continue
    if '--fast-only' not in sys.argv:
        t0 = time.time()
        d = np.load(path)
        best, Den, arg = exact_closed_form(d['H'], int(d['k']), int(d['a']), int(d['m']), int(d['scale_bits']))
        v = F(best, Den)
        r.update(exact_max=float(v), exact_neg=(best < 0), exact_argmax=arg[:5], exact_n_argmax=len(arg),
                 exact_seconds=round(time.time() - t0, 1),
                 bracket_ok=(F(r['max_lo_int'], 1 << r['S']) <= v <= F(r['max_up_int'], 1 << r['S'])))
    r['machine'] = f'{platform.node()} {platform.processor() or platform.machine()} python{platform.python_version()} numpy{np.__version__}'
    print(json.dumps(r), flush=True)
    with open('results.jsonl', 'a') as fh:
        fh.write(json.dumps(r) + '\n')
