"""r52_ledger_claude.py -- CPU ledger for referee R52: total cap 5400 core-s (1.5 core-hours) over all runs.
Each run gets an allotment; it refuses to start if the ledger plus the allotment exceeds the cap, stops its own
work when its process CPU exceeds the allotment (budget_left() <= 0), and records its CPU on exit."""
import os, time, atexit

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results', 'r52_claude')
LEDGER = os.path.join(RES, 'cpu_ledger.txt')
CAP = 5400.0
_state = {}


def total():
    tot = 0.0
    if os.path.exists(LEDGER):
        with open(LEDGER) as fh:
            for line in fh:
                if line.strip() and not line.startswith('#'):
                    tot += float(line.split()[0])
    return tot


def start(tag, allot):
    os.makedirs(RES, exist_ok=True)
    used = total()
    if used + allot > CAP:
        raise SystemExit('ledger %.0f + allot %.0f > cap %.0f: refusing %s' % (used, allot, CAP, tag))
    _state.update(tag=tag, allot=allot, t0=time.process_time())
    atexit.register(_record)
    import signal, sys
    signal.signal(signal.SIGTERM, lambda *a: sys.exit(3))   # `timeout` kills still reach the ledger


def _children():
    import resource
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def cpu():
    """own CPU plus CPU of finished child processes (e.g. rv7_brute)"""
    return time.process_time() - _state['t0'] + _children()


def budget_left():
    return _state['allot'] - cpu()


def _record():
    with open(LEDGER, 'a') as fh:
        fh.write('%.1f %s %s\n' % (cpu(), _state['tag'], time.strftime('%Y-%m-%dT%H:%M:%S')))
