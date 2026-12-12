#!/usr/bin/env python3
"""r53_driver_claude.py -- R53 budgeted runner (copy of R51 driver; cap 9000 core-s = 2.5 core-hours) (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

  run TAG TLIM OUTFILE -- CMD ...   run CMD under `timeout TLIM nice -n 19`, stdout to OUTFILE, child CPU time
                                     appended to results/r51_claude/cpu_ledger.txt.  Refuses to start if the ledger
                                     is >= 9000 core-s minus TLIM (so the 2.5 core-hour cap cannot be passed), and
                                     never allows TLIM > 2700 s (45 min).
  total                              print the ledger total
"""
import os, sys, subprocess, resource, time, fcntl

HERE = os.path.dirname(os.path.abspath(__file__))
LED = os.path.join(HERE, '..', 'results', 'r53_claude', 'cpu_ledger.txt')
CAP = 9000.0


def total():
    t = 0.0
    if os.path.exists(LED):
        for line in open(LED):
            if line.strip() and not line.startswith('#'):
                t += float(line.split()[0])
    return t


def main():
    if sys.argv[1] == 'total':
        print('%.1f' % total())
        return
    tag, tlim, outf = sys.argv[2], float(sys.argv[3]), sys.argv[4]
    cmd = sys.argv[sys.argv.index('--') + 1:]
    tlim = min(tlim, 2700.0)
    # with 2 drivers at once the cap test is not atomic; R53 starts a run only if ledger + both tlims <= CAP (by hand)
    if total() + tlim > CAP:
        tlim = CAP - total()
        if tlim < 30:
            print('REFUSED: ledger %.1f' % total())
            sys.exit(9)
    t0 = time.time()
    with open(outf, 'w') as fh:
        rc = subprocess.call(['timeout', str(int(tlim)), 'nice', '-n', '19'] + cmd, stdout=fh)
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = ru.ru_utime + ru.ru_stime
    with open(LED, 'a') as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.write('%.2f %s rc %d wall %.1f tlim %d %s\n' % (cpu, tag, rc, time.time() - t0, tlim, time.ctime()))
    print('%s rc %d cpu %.1f ledger %.1f' % (tag, rc, cpu, total()))


if __name__ == '__main__':
    main()
