"""Referee (g12): real-scale mutation test.  For sampled representatives, find h = max_I h by
g7f_window2 dec at T = 18, 17, ... (first FAIL at T gives h = T+1), then require hexact dec h OK,
hexact dec h-1 FAIL, and own single-window DP (ref_window) at hexact's witness x to give >= h."""
import random, subprocess, time, sys
random.seed(4242)
D = open('../D_anti_n12_r16.txt').read().splitlines()
idx = random.sample(range(len(D)), int(sys.argv[1]))
def run(cmd, inp, to=30):
    try: return subprocess.run(['timeout', str(to)] + cmd, input=inp, capture_output=True, text=True).stdout
    except Exception as ex: return "ERR"
t0 = time.time(); log = []; bad = 0; undec = 0
for i in idx:
    A = D[i].split('#')[1].split(); s = " ".join(A) + "\n"
    h = None
    for T in range(18, 0, -1):
        o = run(['./g7fw2_ref', str(T)], D[i] + "\n")
        if ' FAIL ' in o: h = T + 1; break
        if ' OK ' not in o: break
    if h is None: undec += 1; log.append("line %d: g7f timed out / undecided" % (i + 1)); continue
    ok = run(['./hexact_ref', 'dec', str(h)], s, 60); fl = run(['./hexact_ref', 'dec', str(h - 1)], s, 60)
    x = int(fl.split('x=')[1].split()[0]) if 'FAIL' in fl else None
    hw = run(['./ref_window'], "%d %s" % (x, s), 60).strip() if x is not None else None
    good = 'OK' in ok and 'FAIL' in fl and hw not in (None, '', 'ERR') and int(hw) >= h
    bad += not good
    log.append("line %d M %s h %d: hexact dec h %s, dec h-1 %s x=%s, own window h=%s %s" % (i + 1, A[-1], h, 'OK' if 'OK' in ok else 'NO', 'FAIL' if 'FAIL' in fl else 'NO', x, hw, '' if good else '<<< CHECK'))
log.append("sampled %d decided %d bad %d time %.1f s" % (len(idx), len(idx) - undec, bad, time.time() - t0))
open('mutation_real_scale.txt', 'w').write("\n".join(log) + "\n"); print("\n".join(log))
