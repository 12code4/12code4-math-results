"""Brute force of Lemma 3 against a closure computed by the C builder.
The grammar rules (free list, child entry, exit lift, exit restriction) come
from grammar.py; the set of types and (type, exit) variables comes from the
gbuild output, so every real DFS tree is checked to be a derivation of the
C-built system.  usage: python3 bruteforce_c.py CONFIG DAGDIR nmax"""
import sys
import numpy as np
from grammar import Grammar
import bruteforce as bf
import cdag


def read_cfg(path):
    d = {}
    for line in open(path):
        k, *v = line.split()
        d[k] = v
    cells = list(map(int, d['cells'][1:]))
    return dict(order=list(map(int, d['order'])), root_order=list(map(int, d['root_order'])),
                exit_mode=d['exit'][0], window=list(zip(cells[0::2], cells[1::2])))


class CGrammar(Grammar):
    def __init__(self, cfg, dagdir):
        super().__init__(**read_cfg(cfg))
        S, info = cdag.load(dagdir)
        self.tlist = [(bool(r), int(m)) for r, m in zip(info['type_root'], info['type_mask'])]
        self.types = {t: i for i, t in enumerate(self.tlist)}
        self.var = {(int(t), int(o)): i for i, (t, o) in enumerate(zip(info['var_type'], info['var_exit']))}
        assert self.tlist[0] == self.root_type()

    def closure(self, verbose=False):
        return len(self.tlist), len(self.var)


if __name__ == '__main__':
    g = CGrammar(sys.argv[1], sys.argv[2])
    nmax = int(sys.argv[3])
    print('closure (from C):', g.closure())
    A, pairs, fails = bf.check_config(g, nmax)
    print('A(n) =', A)
    print('total pairs', sum(pairs), 'failures', fails)
