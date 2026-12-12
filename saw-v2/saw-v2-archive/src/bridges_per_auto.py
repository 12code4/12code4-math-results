"""Production driver for bridges_per.c: certified runs at increasing Wmax within a time budget.

For W = W0, W0+dW, ...: run `bper ... --run W PRED` (Newton on rho = 1, then the certified pass at
x_c = x_newton (1 + eps)), post-process exactly with bridges_per_post.py, keep the raw output and the
certificate. Stops when the predicted time of the next W (ratio of the last two runtimes) would exceed
the remaining budget. PRED for the next W is extrapolated from the last two certified bounds.

Usage: python3 bridges_per_auto.py BPER LAT "HA HB SC SD" OFF PRED W0 DW BUDGET_SECONDS OUTPREFIX [WMAXCAP]
  OFF = comma list of class offsets or "-".
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    bper, lat, hs, off, pred, W0, dW, budget, prefix = sys.argv[1:10]
    wcap = int(sys.argv[10]) if len(sys.argv) > 10 else 10 ** 9
    h = hs.split()
    W, dW, budget, pred = int(W0), int(dW), float(budget), float(pred)
    offarg = [] if off == '-' else ['--off', off]
    T0 = time.time()
    times, bounds = [], []
    while W <= wcap:
        t = time.time()
        out = f'{prefix}_W{W}.txt'
        cmd = [bper, lat] + h + offarg + ['--run', str(W), repr(pred), '--newton', '8', '--eps', '1e-9']
        with open(out, 'w') as fh:
            fh.write('# command: ' + ' '.join(cmd) + '\n')
            fh.flush()
            r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
        dt = time.time() - t
        if r.returncode != 0:
            print(f'AUTO W={W} FAILED rc={r.returncode} ({dt:.0f}s)'); sys.stdout.flush()
            break
        p = subprocess.run([sys.executable, os.path.join(HERE, 'bridges_per_post.py'), 'post', out,
                            '--cert-out', f'{prefix}_W{W}_cert.txt'], capture_output=True, text=True)
        line = [z for z in p.stdout.splitlines() if z.startswith(('CERTIFIED', 'NOT'))]
        print(f'AUTO W={W} time={dt:.1f}s :: {line[0] if line else p.stdout[-300:]}'); sys.stdout.flush()
        b = None
        if line and line[0].startswith('CERTIFIED'):
            b = float(line[0].split(' = ')[-1].split(' >=')[0])
        times.append(dt)
        if b is not None:
            bounds.append(b)
        if len(bounds) >= 2:
            pred = bounds[-1] + 0.8 * (bounds[-1] - bounds[-2])
        elif bounds:
            pred = bounds[-1] * 1.0005
        nxt = times[-1] * (times[-1] / times[-2] if len(times) >= 2 and times[-2] > 1 else 2.5) ** (1.0)
        if time.time() - T0 + nxt > budget:
            print(f'AUTO stop: next W predicted {nxt:.0f}s, elapsed {time.time() - T0:.0f}s, budget {budget:.0f}s')
            break
        W += dW


if __name__ == '__main__':
    main()
