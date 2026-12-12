"""Bridge to the C builder: write a config, run gbuild, load its DAG."""
import os
import subprocess
import numpy as np
from system import System

HERE = os.path.dirname(os.path.abspath(__file__))


def write_config(path, order, window, root_order=range(6), exit_mode='union'):
    with open(path, 'w') as f:
        f.write('order %s\n' % ' '.join(map(str, order)))
        f.write('root_order %s\n' % ' '.join(map(str, root_order)))
        f.write('exit %s\n' % exit_mode)
        f.write('cells %d %s\n' % (len(window), ' '.join('%d %d' % c for c in window)))


def run_gbuild(cfg, outdir):
    r = subprocess.run([os.path.join(HERE, 'gbuild'), cfg, outdir],
                       capture_output=True, text=True, check=True)
    return r.stderr


def load(outdir):
    meta = {}
    for line in open(os.path.join(outdir, 'meta.txt')):
        k, v = line.split()
        meta[k] = int(v)

    def arr(name, dt):
        return np.fromfile(os.path.join(outdir, name), dtype=dt)
    lv = arr('node_level.u8', np.uint8)
    start = np.nonzero(lv == 0)[0]
    levels = []
    for L in range(6):
        s = arr('e%d_src.i32' % L, np.int32)
        if len(s) == 0:
            break
        levels.append((s, arr('e%d_dst.i32' % L, np.int32), arr('e%d_var.i32' % L, np.int32)))
    S = System(meta['nvars'], meta['nnodes'], start, levels,
               arr('end_node.i32', np.int32), arr('end_var.i32', np.int32),
               root_var=meta['root_var'])
    S.node_level = lv
    info = dict(meta=meta,
                type_root=arr('type_root.u8', np.uint8), type_mask=arr('type_mask.u64', np.uint64),
                var_type=arr('var_type.i32', np.int32), var_exit=arr('var_exit.u64', np.uint64))
    return S, info
