#!/usr/bin/env python3
"""Process every new V_<a>_<b>_<c>_<d>_<e>_<f>.u64 in ../inbox with progB.
Writes out_<same name>.txt next to this script. One pass; call repeatedly to poll.
Skips a file whose size is not 8*2^n or still changing; skips (with a note) a file whose
estimated runtime exceeds --max-hours.
"""
import os, re, sys, time, hashlib, subprocess, argparse, platform
HERE = os.path.dirname(os.path.abspath(__file__))
INBOX = os.path.join(os.path.dirname(HERE), "inbox")
sys.path.insert(0, HERE)
import finalize

RATE = 1.5e9          # measured state elements per second per modulus pass (4 threads, this VM; 1.4-2.0e9 seen)

def sha256(fn):
    h = hashlib.sha256()
    with open(fn, "rb") as F:
        for blk in iter(lambda: F.read(1 << 24), b""): h.update(blk)
    return h.hexdigest()

def git_head():
    try: return subprocess.run(["git", "-C", HERE, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception: return "?"

def process(fn, args):
    name = os.path.basename(fn)
    m = re.fullmatch(r"V_(\d+)_(\d+)_(\d+)_(\d+)_(\d+)_(\d+)\.u64", name)
    if not m: return
    out = os.path.join(args.outdir, f"out_{name}.txt")
    if os.path.exists(out): return
    L = tuple(map(int, m.groups()))
    n = L[0]*L[2]*L[5]
    s1 = os.path.getsize(fn); time.sleep(args.settle); s2 = os.path.getsize(fn)
    if s1 != s2 or s2 != 8*(1 << n):
        print(f"[{name}] size {s2} (expected {8*(1<<n)}), not stable/complete yet; skipping this pass", flush=True)
        return
    work = os.path.join("/tmp/progB_work", name); os.makedirs(work, exist_ok=True)
    plan = os.path.join(work, "plan.txt")
    t0 = time.time()
    pl = subprocess.run([sys.executable, f"{HERE}/plan.py", "3", *map(str, L), "--out", plan,
                         "--budget-gb", str(args.budget_gb), "--iters", str(args.iters), "--seeds", "4"],
                        capture_output=True, text=True)
    if pl.returncode:
        with open(out, "w") as F: F.write(f"# progB: planning failed for {name}\n{pl.stderr}\n")
        return
    plan_line = pl.stdout.strip()
    wk = float(re.search(r"work_elems=([0-9.e+]+)", plan_line).group(1))
    est_h = 2 * wk / RATE / 3600
    print(f"[{name}] {plan_line}  est ~{est_h*60:.1f} min (2 moduli)", flush=True)
    digest = sha256(fn)
    if est_h > args.max_hours:
        with open(out, "w") as F:
            F.write(f"# progB result for {name}\ninput_sha256 {digest}\nNOT RUN: estimated runtime {est_h:.2f} h exceeds limit {args.max_hours} h\nplan {plan_line}\n")
        return
    raw = os.path.join(work, "raw.txt")
    t1 = time.time()
    r = subprocess.run([f"{HERE}/progB", plan, fn, raw, "--threads", str(args.threads)], capture_output=True, text=True)
    if r.returncode:
        with open(out, "w") as F: F.write(f"# progB FAILED for {name}\ninput_sha256 {digest}\n{r.stderr}\n")
        print(f"[{name}] FAILED: {r.stderr.strip()}", flush=True)
        return
    D, lines, best = finalize.report(raw)
    progsha = sha256(os.path.join(HERE, "progB.c"))
    with open(out, "w") as F:
        F.write(f"# progB (independent checker) result for {name}\n")
        F.write(f"input_file {name}\ninput_sha256 {digest}\n")
        F.write(f"lattice_HNF_rows (a,0,0),(b,c,0),(d,e,f) with (a,b,c,d,e,f) = {L}\nn {n}\n")
        F.write("quantity: for each popcount sector p, max over b with |b|=p of (TV)(b)/V(b), exact\n")
        F.write("method: edge-by-edge mixed-radix sweep, arithmetic mod 2^64 and 2^63-25 (+2^61-1 if needed), CRT\n")
        F.write(f"plan: {plan_line}\n")
        for ln in lines: F.write(ln + "\n")
        F.write(f"progB_runtime_s {D['runtime_s'][0]}\nprogB_peak_rss_MB {int(D['peak_rss_kb'][0])/1024:.0f}\n")
        F.write(f"peak_state_elements {D['peak_state_elems'][0]}\nthreads {D['threads'][0]}\n")
        F.write(f"wall_incl_planning_s {time.time()-t0:.1f}\n")
        F.write(f"machine: {platform.node()} {os.cpu_count()} cpus, cloud VM (Intel Xeon @2.30GHz, 15 GB RAM)\n")
        F.write(f"progB.c sha256 {progsha}\nrepo HEAD {git_head()} (progB files uncommitted at run time unless the lead committed them)\n")
    print(f"[{name}] done in {time.time()-t1:.1f}s; {lines[-1]}", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget-gb", type=float, default=9.0)
    ap.add_argument("--max-hours", type=float, default=1.2)
    ap.add_argument("--iters", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--settle", type=float, default=20.0)
    ap.add_argument("--inbox", default=INBOX)
    ap.add_argument("--outdir", default=HERE)
    a = ap.parse_args()
    import fcntl
    lock = open("/tmp/progB.lock", "w"); fcntl.flock(lock, fcntl.LOCK_EX)   # serialise with manual test runs
    for fn in sorted(os.listdir(a.inbox)):
        process(os.path.join(a.inbox, fn), a)
