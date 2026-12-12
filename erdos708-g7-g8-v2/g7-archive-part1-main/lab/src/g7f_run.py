"""Driver for the J41 finite-range pipeline (notes/g7-2026-11-claude.md §5).

  python src/g7f_run.py MLO MHI OUTPREFIX [--T 9] [--step S --offset O] [--part K N] [--deadline SEC] [ENUM_FLAGS...]

For each composite M in [MLO, MHI] (and M = O mod S if given), one M at a time, it runs
  g7f_enum M M [flags] | g7f_window T          (two processes = two cores)
and appends to
  OUTPREFIX.enum.txt   the per-M census line of the window-free stage,
  OUTPREFIX.win.txt    one line per finished M:  "M <M> residue <n> OK <a> FAIL <b> CAP <c> nodes <N> maxnodes <x> wall <s>",
                       followed by every non-OK window line of that M (and, for each FAIL, the exact
                       uncapped h on the CRT-lifted window by the refereed n5_referee.h_exact).
The last line of OUTPREFIX.win.txt is
  "# COMPLETED M in [MLO, Mdone] ..."  -- the range actually finished (with --deadline it may be a
prefix; M > Mdone was NOT done).  --deadline: do not start a new M after SEC seconds.  If the job is
killed there is no COMPLETED line; then only the M with a full "M ..." line are done.
--part K N: stage 2 handles only the residue sets of each M with index = K mod N (stage 1 runs in
full in every part); the per-M line then reads "M <M> part K/N residue <n_part> ...".  The N parts of
one M together cover R(M) exactly once (merge and check: src/g7f_merge.py).  A SKIP from stage 2
(element >= 4096, impossible for M <= 440) counts as CAP.
Exit status 0 iff the whole requested range was finished with FAIL = CAP = 0.
"""
import sys, os, subprocess, time, threading
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def crt(pairs):
    t, m = 0, 1
    for r, q in pairs:
        k = ((r - t) * pow(m, -1, q)) % q
        t += m * k
        m *= q
    return t % m, m


def run_one_M(M, T, eflags, part=(0, 1)):
    t0 = time.time()
    enum = subprocess.Popen([os.path.join(HERE, 'g7f_enum'), str(M), str(M)] + eflags,
                            stdout=subprocess.PIPE, text=True)
    win = subprocess.Popen([os.path.join(HERE, 'g7f_window'), str(T), '--part', str(part[0]), str(part[1])],
                           stdin=subprocess.PIPE,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    st = {'OK': 0, 'FAIL': 0, 'CAP': 0, 'nodes': 0, 'max': 0, 'maxline': None}
    bad = []

    def reader():
        for line in win.stdout:
            parts = line.split()
            if 'OK' in parts:
                st['OK'] += 1
                nd = int(parts[parts.index('OK') + 1])
                st['nodes'] += nd
                if nd > st['max']:
                    st['max'], st['maxline'] = nd, line.strip()
            else:
                bad.append(line.strip())
                st['FAIL' if 'FAIL' in parts else 'CAP'] += 1
    th = threading.Thread(target=reader)
    th.start()
    census, nres, idx = [], 0, 0
    for line in enum.stdout:
        if line.startswith('R '):
            win.stdin.write(line)
            if idx % part[1] == part[0]:
                nres += 1
            idx += 1
        else:
            census.append(line)
    win.stdin.close()
    th.join()
    err = win.stderr.read()
    enum.wait(); win.wait()
    if enum.returncode != 0 or win.returncode != 0:
        raise RuntimeError(f"M={M}: enum rc {enum.returncode}, window rc {win.returncode}: {err}")
    if st['OK'] + st['FAIL'] + st['CAP'] != nres:
        raise RuntimeError(f"M={M}: {nres} residue sets in this part, but stage 2 answered "
                           f"{st['OK'] + st['FAIL'] + st['CAP']}")
    return census, nres, st, bad, time.time() - t0


def main():
    a = sys.argv[1:]
    Mlo, Mhi, pref = int(a[0]), int(a[1]), a[2]
    rest = a[3:]
    T, step, off, deadline, eflags, part = 9, 1, 0, None, [], (0, 1)
    i = 0
    while i < len(rest):
        if rest[i] == '--T':
            T = int(rest[i + 1]); i += 2
        elif rest[i] == '--step':
            step = int(rest[i + 1]); i += 2
        elif rest[i] == '--offset':
            off = int(rest[i + 1]); i += 2
        elif rest[i] == '--part':
            part = (int(rest[i + 1]), int(rest[i + 2])); i += 3
        elif rest[i] == '--deadline':
            deadline = float(rest[i + 1]); i += 2
        else:
            eflags.append(rest[i]); i += 1
    from n5_referee import h_exact, check_witness
    t0 = time.time()
    fe = open(pref + '.enum.txt', 'w')
    fw = open(pref + '.win.txt', 'w')
    fw.write(f"# g7f_run M in [{Mlo},{Mhi}] step {step} offset {off} part {part[0]}/{part[1]} T={T} "
             f"enum flags {eflags}\n")
    fw.flush()
    tot = {'res': 0, 'OK': 0, 'FAIL': 0, 'CAP': 0, 'nodes': 0}
    Mdone = Mlo - 1
    stopped = None
    for M in range(Mlo, Mhi + 1):
        if (M - off) % step:
            continue
        if deadline is not None and time.time() - t0 > deadline:
            stopped = 'deadline'
            break
        census, nres, st, bad, wall = run_one_M(M, T, eflags, part)
        for c in census:
            fe.write(c)
        fe.flush()
        ptag = f" part {part[0]}/{part[1]}" if part[1] > 1 else ""
        fw.write(f"M {M}{ptag} residue {nres} OK {st['OK']} FAIL {st['FAIL']} CAP {st['CAP']} nodes {st['nodes']} "
                 f"maxnodes {st['max']} wall {wall:.1f}\n")
        for b in bad:
            fw.write(b + "\n")
            if ' FAIL ' in b:
                p = b.split()
                A = [int(x) for x in p[1:p.index('FAIL')]]
                pairs = []
                for tok in p:
                    if tok.count(':') == 2:
                        pr, q, r = map(int, tok.split(':'))
                        pairs.append((r, q))
                t, mod = crt(pairs)
                lo = t if t > 0 else t + mod
                h, w = h_exact(A, lo)
                fw.write(f"#   exact uncapped h on window start {lo}: {h}; witness ok {check_witness(A, w, lo)}\n")
        fw.flush()
        tot['res'] += nres
        for k in ('OK', 'FAIL', 'CAP', 'nodes'):
            tot[k] += st[k]
        Mdone = M
    tail = (f"# COMPLETED M in [{Mlo},{Mdone}]" + (f" ONLY ({stopped}; requested [{Mlo},{Mhi}], M > {Mdone} not done)"
                                                  if Mdone < Mhi else "")
            + f"; residue sets {tot['res']}; OK {tot['OK']} FAIL {tot['FAIL']} CAP {tot['CAP']}; "
              f"nodes {tot['nodes']}; wall {time.time()-t0:.1f}s\n")
    fw.write(tail)
    fw.close(); fe.close()
    print(tail.strip())
    full = (Mdone >= Mhi) or all((M - off) % step for M in range(Mdone + 1, Mhi + 1))
    return 0 if full and tot['FAIL'] == 0 and tot['CAP'] == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
