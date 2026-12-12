#!/usr/bin/env python3
"""r48_driver_claude.py -- budgeted runner for R48 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

usage: r48_driver_claude.py TAG OUTFILE CMD...
Refuses to start if the ledger results/r48_claude/cpu_ledger.txt already holds >= BUDGET core-seconds (7200 =
2 core-hours); runs CMD under `timeout 1800 nice -n 19`, stdout to OUTFILE, and appends the child's user+sys
CPU seconds to the ledger.  The C program also gets a CAP argument = min(1750, remaining budget)."""
import os, sys, subprocess, resource

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results', 'r48_claude')
LEDGER = os.path.join(RES, 'cpu_ledger.txt')
BUDGET = 7200.0


def total():
    t = 0.0
    if os.path.exists(LEDGER):
        for line in open(LEDGER):
            if line.strip() and not line.startswith('#'):
                t += float(line.split()[0])
    return t


def main():
    tag, out = sys.argv[1], sys.argv[2]
    cmd = sys.argv[3:]
    used = total()
    rem = BUDGET - used
    if rem < 60:
        print('budget exhausted: %.1f core-seconds used' % used)
        sys.exit(1)
    cap = min(1750.0, rem - 30)
    cmd = [c.replace('@CAP@', '%.0f' % cap) for c in cmd]
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    with open(out, 'w') as fh:
        rc = subprocess.call(['timeout', '1800', 'nice', '-n', '19'] + cmd, stdout=fh)
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    c = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
    os.makedirs(RES, exist_ok=True)
    with open(LEDGER, 'a') as fh:
        fh.write('%.1f %s rc=%d\n' % (c, tag, rc))
    print('%s rc=%d cpu %.1f ledger %.1f' % (tag, rc, c, used + c))


if __name__ == '__main__':
    main()
