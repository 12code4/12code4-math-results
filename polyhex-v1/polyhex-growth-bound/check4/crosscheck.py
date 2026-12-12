"""Cross-check the C builder against the Python reference (grammar.py):
same set of types, same (type, exit) variables, same monomial count and the
same series for the root variable."""
import sys, os, tempfile
from grammar import Grammar, ball, PAPER_ORDER
from bruteforce import CONFIGS
from system import System
import cdag


def compare(name, cfgd, nser=9):
    g = Grammar(**cfgd)
    g.closure(); g.build_dag()
    Sp = System.from_grammar(g)
    d = tempfile.mkdtemp(dir=os.environ.get('TMPDIR', None))
    cdag.write_config(d + '/cfg', [o for o in g.order], g.W, g.root_order, g.exit_mode)
    log = cdag.run_gbuild(d + '/cfg', d + '/out')
    Sc, info = cdag.load(d + '/out')
    ptypes = set(g.tlist)
    ctypes = set((bool(r), int(m)) for r, m in zip(info['type_root'], info['type_mask']))
    pvars = set((g.tlist[t], o) for t, o in g.vlist)
    cvars = set(((bool(info['type_root'][t]), int(info['type_mask'][t])), int(o))
                for t, o in zip(info['var_type'], info['var_exit']))
    mono = g.monomial_count()
    print('%-8s W=%2d types py/C %d/%d vars %d/%d monomials %d/%d same-types %s same-vars %s'
          % (name, len(g.W), len(ptypes), len(ctypes), len(pvars), len(cvars), mono,
             info['meta']['monomials'], ptypes == ctypes, pvars == cvars))
    sp = Sp.series(nser)[Sp.root_var]
    sc = Sc.series(nser)[Sc.root_var]
    print('   series equal:', sp == sc, sp[1:])
    assert ptypes == ctypes and pvars == cvars and mono == info['meta']['monomials'] and sp == sc


if __name__ == '__main__':
    tests = dict(CONFIGS)
    tests['R1'] = dict(R=1)
    tests['R2rev'] = dict(order=[1, 0, -1, -2, 2, 3], R=2)
    tests['R2+3'] = dict(order=PAPER_ORDER, window=ball(2) + [(3, 0), (3, -1), (2, 1), (3, -2), (1, 2)])
    tests['R2none'] = dict(R=2, exit_mode='none')
    for name, c in tests.items():
        compare(name, c)
