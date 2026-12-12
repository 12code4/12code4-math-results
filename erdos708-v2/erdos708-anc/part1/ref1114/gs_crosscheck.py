"""Referee (ref1114): GS(M; r) via the threshold M*(d) (scan_ref.mstar) equals GS(M; r) via the
direct definition (gs_ref.packable2), for r = 2n-2, n = 10..14: every M <= LIM and SAMPLE random M
up to r^2(r+2)-1.  Also checks GS(M; r) is empty-or-without-M above the scan range is not needed
(Lemma GS), but confirms M* (d) > M never happens for M >= r^2(r+2) on d <= M for a sample."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gs_ref import spf_table, packable2
from scan_ref import mstar
LIM, SAMPLE = int(sys.argv[1]), int(sys.argv[2])
rnd = random.Random(1)
for n in range(10, 15):
    r = 2 * n - 2; top = r * r * (r + 2)
    spf = spf_table(2 * top + 2)
    ms = [0, 0] + [mstar(d, r, spf) for d in range(2, 2 * top + 1)]
    Ms = list(range(2, LIM + 1)) + rnd.sample(range(LIM + 1, top), SAMPLE)
    bad = 0; pairs = 0
    for M in Ms:
        for d in range(2, M + 1):
            pairs += 1
            if (ms[d] > M) != (not packable2(d, M, r, spf)):
                bad += 1
    # Lemma GS(6) spot check: no gap-smooth d for M in [top, 2*top]
    beyond = [M for M in rnd.sample(range(top, 2 * top), 50) if any(ms[d] > M for d in range(2, M + 1))]
    print(f"n={n} r={r}: compared {pairs} (M,d) pairs (all M<={LIM}, {SAMPLE} random M<{top}); "
          f"mismatches {bad}; sampled M in [r^2(r+2), 2r^2(r+2)) with nonempty GS: {beyond}")
