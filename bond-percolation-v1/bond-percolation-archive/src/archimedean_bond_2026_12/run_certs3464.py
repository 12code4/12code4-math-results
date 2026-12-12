"""Re-run both programs on the R3 certificates and their controls; prints a log (Claude, 2026-12-07)."""
import subprocess, time, os, sys, platform
D = os.path.dirname(os.path.abspath(__file__))
SPECS = [("lower", "0.5044672", ("0.153544", "0.101961", "0.101714")),
         ("lower", "0.5044673", ("0.153544", "0.101961", "0.101714")),
         ("upper", "0.5418416", ("0.143435", "0.149096", "0.148602")),
         ("upper", "0.5418415", ("0.143435", "0.149096", "0.148602"))]
os.makedirs("/tmp/w", exist_ok=True)
for kind, p, x in SPECS:
    print(f"\n=== {kind} p = {p}, side law from (q_aa, q_1, q_2) = {x} ===", flush=True)
    t0 = time.time()
    r = subprocess.run([sys.executable, f"{D}/cert3464.py", "R3", kind, p, *x, f"/tmp/w/rc_{kind}_{p}"], capture_output=True, text=True).stdout
    qs = [l for l in r.splitlines() if l.startswith("q-string")][0].split()[1]
    print("--- program 1: cert3464.py (exact laws) -> claude_indep_check")
    print("\n".join(l for l in r.splitlines() if l.startswith(("side law", "q-string", "network", "max-flow", "flow re-check", "RESULT", "peak"))))
    print(f"runtime {time.time()-t0:.1f}s")
    t0 = time.time()
    r2 = subprocess.run([sys.executable, f"{D}/x3464_exact.py", "R3", kind, p, qs], capture_output=True, text=True)
    print("--- program 2: x3464_exact.py"); print(r2.stdout.strip(), r2.stderr.strip()); print(f"runtime {time.time()-t0:.1f}s", flush=True)
