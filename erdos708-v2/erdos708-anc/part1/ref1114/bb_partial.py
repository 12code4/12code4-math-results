"""Referee (ref1114): run the plain branch and bound (tvmax_bb, integer arithmetic, separate
per-prime bound only, no Lagrangian, no floating point) on each M block of a dumped solver input,
with a per-M time limit; report the M it finished, for comparison with the Lagrangian DP.
Usage: python3 bb_partial.py BB_BINARY INPUT_DUMP PER_M_SECONDS TOTAL_SECONDS
"""
import sys, subprocess, time
bb, dump, per, total = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
lines = open(dump).read().split("\n")
blocks = []; i = 0
while i < len(lines):
    if not lines[i].strip():
        i += 1; continue
    M, K, P, n = map(int, lines[i].split())
    blocks.append((M, "\n".join(lines[i:i + 2 + P + K]) + "\n", K)); i += 2 + P + K
blocks.sort(key=lambda b: (b[2], b[0]))   # easiest (fewest candidate elements) first
t0 = time.time(); done = []; skipped = []
for M, b, _ in blocks:
    if time.time() - t0 > total:
        skipped.append(M); continue
    try:
        out = subprocess.run([bb], input=b, capture_output=True, text=True, timeout=per).stdout.split()
        print(f"M={out[0]} maxTV={out[1]} nodes={out[2]} witness {sorted(map(int, out[3:]))}", flush=True)
        done.append(M)
    except subprocess.TimeoutExpired:
        skipped.append(M)
print(f"# finished {len(done)} of {len(blocks)} M; not finished (timeout {per}s per M or total cap): {sorted(skipped)}")
print(f"# wall {time.time()-t0:.0f}s")
