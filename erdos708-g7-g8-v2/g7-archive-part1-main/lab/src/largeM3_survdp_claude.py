#!/usr/bin/env python3
"""largeM3_survdp_claude.py -- run the refereed ZV DP (l3_zv_claude.dp, staged peels as in largeM_nfsample_claude)
on the SURV lines of a largeM3 'mid' log (Claude Opus 5.5 agent, 2026-11-28).  usage: LOGFILE"""
import sys, os, time
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM_nfsample_claude as NFS

t0 = time.process_time()
st = Counter()
with open(sys.argv[1]) as fh:
    for line in fh:
        if line.startswith('SURV'):
            v = list(map(int, line.split()[1:]))
            M, A = v[0], tuple(v[1:])
            H, stage = NFS.staged(A, M)
            st[(H, stage)] += 1
            print('DP', M, ' '.join(map(str, A)), 'H', H, 'stage', stage)
print('# survdp %s: (H, peel stage) histogram %s cpu %.1f' % (sys.argv[1], dict(sorted(st.items())),
                                                            time.process_time() - t0))
