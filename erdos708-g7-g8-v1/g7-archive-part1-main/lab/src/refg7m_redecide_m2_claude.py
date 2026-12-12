#!/usr/bin/env python3
"""refg7m_redecide_m2_claude.py -- re-decide the K lines of a g(7) frontier certificate
with the independent exact checker refg7m_exact_m2_claude (machine 2).

A K line of a g7f certificate reads   "K <id> <M0> <T> p e p e ...";
it claims: max over all windows of length M0 of h(prod p^e) <= T.
The checker reads "M T p e ..." and prints "OK|FAIL|CAP M <M> T <T> p^e ... nodes N time S".

This driver
  * selects K lines by an M0 range (or an id file), checks ids are unique,
  * shuffles them with a fixed seed (so a FAIL is not hidden behind slow lines),
  * runs them through ONE persistent checker process, one line at a time,
  * writes "<id> <checker output>" lines to <out>.partN.txt, stopping a part when its
    wall-time budget is spent (default 1700 s, i.e. under 30 min), and
  * on restart skips every id already decided in earlier parts (resume after a container restart).
`--summary` prints OK/FAIL/CAP counts per M0 over all parts and checks that the
decided ids are exactly the selected ones.

Usage (one part per invocation; repeat until it prints "ALL DONE"):
  gcc -O2 -o /tmp/refg7m_exact src/refg7m_exact_m2_claude.c
  python3 src/refg7m_redecide_m2_claude.py --cert CERT.txt.gz --m0 99 120 \
      --exe /tmp/refg7m_exact --out results/refg7m_99_m2_claude/klines
  python3 src/refg7m_redecide_m2_claude.py --cert CERT.txt.gz --m0 99 120 \
      --out results/refg7m_99_m2_claude/klines --summary
Python stdlib only; 1 core.
"""
import argparse, glob, gzip, os, random, re, select, subprocess, sys, time
from collections import Counter, defaultdict


def read_klines(path, m0lo, m0hi, idfile):
    want = None
    if idfile:
        with open(idfile) as f:
            want = {ln.split()[0] for ln in f if ln.strip()}
    op = gzip.open if path.endswith(".gz") else open
    sel, seen = {}, set()
    with op(path, "rt") as f:
        for ln in f:
            if not ln.startswith("K "):
                continue
            t = ln.split()
            kid, m0, T = t[1], int(t[2]), int(t[3])
            if kid in seen:
                sys.exit(f"duplicate K id {kid} in {path}")
            seen.add(kid)
            if want is not None and kid not in want:
                continue
            if want is None and not (m0lo <= m0 <= m0hi):
                continue
            pe = t[4:]
            if len(pe) % 2:
                sys.exit(f"malformed K line {kid}")
            sel[kid] = (m0, T, " ".join(pe))
    if want is not None and set(sel) != want:
        sys.exit(f"{len(want - set(sel))} requested ids not in certificate")
    return sel


def decided(out):
    res = {}
    for p in sorted(glob.glob(out + ".part*.txt")):
        with open(p) as f:
            for ln in f:
                t = ln.split()
                if len(t) >= 2 and t[1] in ("OK", "FAIL", "CAP"):
                    if t[0] in res:
                        sys.exit(f"id {t[0]} decided twice ({p})")
                    res[t[0]] = (t[1], ln.rstrip("\n"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cert", required=True)
    ap.add_argument("--m0", nargs=2, type=int, default=[0, 10**9])
    ap.add_argument("--ids", help="file whose first column lists the K ids to decide")
    ap.add_argument("--exe", default="./refg7m_exact_m2_claude")
    ap.add_argument("--out", required=True, help="output prefix; parts are <out>.partN.txt")
    ap.add_argument("--seed", type=int, default=99)
    ap.add_argument("--cap", default="30000000", help="checker node cap per line")
    ap.add_argument("--budget", type=float, default=1700.0, help="wall seconds per part")
    ap.add_argument("--line-timeout", type=float, default=0.0,
                    help="wall seconds per line (0 = none); a line over it is killed and logged as CAP")
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()

    sel = read_klines(a.cert, a.m0[0], a.m0[1], a.ids)
    done = decided(a.out)
    extra = set(done) - set(sel)
    if extra:
        sys.exit(f"{len(extra)} decided ids are not in the selection (wrong --out?)")

    if a.summary:
        by = defaultdict(Counter)
        for kid, (v, _) in done.items():
            by[sel[kid][0]][v] += 1
        tot = Counter()
        for m0 in sorted(by):
            print(f"M0 {m0}: " + " ".join(f"{k} {by[m0][k]}" for k in ("OK", "FAIL", "CAP")))
            tot.update(by[m0])
        sel_by = Counter(m0 for m0, _, _ in sel.values())
        print(f"selected {len(sel)} K lines (" + ", ".join(f"M0={m}: {c}" for m, c in sorted(sel_by.items())) + ")")
        print(f"decided {len(done)}: OK {tot['OK']} FAIL {tot['FAIL']} CAP {tot['CAP']}; "
              f"undecided {len(sel) - len(done)}")
        for kid, (v, ln) in sorted(done.items()):
            if v != "OK":
                print("NOT OK:", ln)
        return

    todo = sorted(set(sel) - set(done), key=lambda k: (sel[k][0], k))
    random.Random(a.seed).shuffle(todo)
    if not todo:
        print("ALL DONE")
        return
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    n = len(glob.glob(a.out + ".part*.txt")) + 1
    part = f"{a.out}.part{n}.txt"
    def start():
        return subprocess.Popen([a.exe, "--cap", a.cap], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                text=True, bufsize=1)
    proc = start()
    t0 = time.time()
    cnt = Counter()
    with open(part, "w") as f:
        for kid in todo:
            if time.time() - t0 > a.budget:
                break
            m0, T, pe = sel[kid]
            proc.stdin.write(f"{m0} {T} {pe}\n")
            proc.stdin.flush()
            if a.line_timeout > 0:
                r, _, _ = select.select([proc.stdout], [], [], a.line_timeout)
                if not r:  # over the per-line wall limit: log as CAP, restart the checker
                    proc.kill()
                    proc.wait()
                    f.write(f"{kid} CAP M {m0} T {T} {pe} timeout {a.line_timeout:.0f}\n")
                    f.flush()
                    cnt["CAP"] += 1
                    proc = start()
                    continue
            out = proc.stdout.readline().strip()
            v = out.split()[0] if out else "ERR"
            if v not in ("OK", "FAIL", "CAP") or not re.search(rf"\bM {m0} T {T}\b", out):
                proc.kill()
                sys.exit(f"checker output not understood for {kid}: {out!r}")
            f.write(f"{kid} {out}\n")
            f.flush()
            cnt[v] += 1
    proc.stdin.close()
    proc.wait()
    left = len(todo) - sum(cnt.values())
    print(f"{part}: OK {cnt['OK']} FAIL {cnt['FAIL']} CAP {cnt['CAP']} in {time.time() - t0:.0f} s; "
          f"{left} left" + ("" if left else "; ALL DONE"))


if __name__ == "__main__":
    main()
