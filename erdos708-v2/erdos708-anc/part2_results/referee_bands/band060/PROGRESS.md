# refband060 — independent referee of S36–S43 (0.65 / 0.6 bands), PROGRESS
Rules: own code first; nice 19; <= 2 cores; nothing in repo edited.
- [x] item 2 VVsigma / VV3 (own enumeration + brute force)
- [~] item 3 own exact checker D3Y / X6C (+ generic D_qL for item 4)
- [ ] item 4 coverage of work065y / work060y
- [ ] item 1 paper
- [ ] item 5 guards (optional)
## log
- item 2 DONE: own generator vv/shapes.py: 200,131 connected primitive S=50 shapes; maxima 11/25, 16/29, 12/19, 20/31; VV3 max 9/31 at (2,3,5);
  not-connected bound max(4/50, 2/5+2/50) = 11/25 (paper). Brute force vv/brute.c: v3<=300 4,093,963 antichain triples (matches), v3<=700 54,541,537: 0 fails, max ratio exactly 1.
- item 3: own exact checker chk/rows.py (+fl.py float search, cert.py, fail.py). n0 reproduced: D3Y 290/269/240 pass, X6C 104/98/89 pass;
  X6C certified FAIL at all 341 T at 103/97/88; D3Y 0.6 n=289 certified FAIL at all 2709 grid points. X6C every n n0..1000 + every 50th to 5000: all pass (out/x6c_sweep.txt).
- XV7 (REF-2 checker rerun): c=3/5 every n in [154,931], FALSE 1455/1455 at 153; c=13/20 every n in [129,759], FALSE at 128.
- hand-overs: S23 X6 pass 409 (0.6) / 340 (0.65), fail 408/339; S23 XV6 (REF-2 xv6.py) pass 931/759, fail 930/758.
- D3Y certified FAIL at all 2709 grid points also at n=268 (c=31/50) and n=239 (c=13/20).
- LOC tail (own loc/tail.py): N_t = 13479 at c=3/5, 4648 at 13/20 (journal's 16245 is conservative). LOC scan via REF-2 loc.c in loc/loc060_out.txt (resumed in queue2.sh).
- running: cov060 (cov/cov.py, own thresholds) ; queue2.sh: LOC resume -> cov065 -> D3Y pass sweeps.

## STOPPED on coordinator wrap-up request (2026-12-04 ~18:35 UTC)
- D3Y n=290 (c=3/5): certified FAIL at 2708/2709 grid points; the one uncertified point (T=206/100, lam=1) is the authors' pass point. Consistent.
- Post hoc read of the authors' lower060/d3y.py and x6c.py (after my n0 comparison): same formulas as my rows.py (klo, E, Psi, m0-branch V-term, tau-branch coefficients).
- cov060 (own thresholds) STOPPED (out/thr060_mine.tsv has n=15..233; resumable: `cd cov; nice -19 python3 cov.py 060 15 289 ../out/thr060_mine.tsv 154` skips done n).
- NOT RUN: cov065 (`cd cov; nice -19 python3 cov.py 065 15 239 ../out/thr065_mine.tsv 129`), cmp.py for both bands
  (`cd cov; python3 cmp.py 060 ../out/thr060_mine.tsv <work060y.tsv> <work060.tsv> 289`, same for 065 with 239),
  D3Y pass sweeps (`chk/sweep.sh D3Y "13/20 240" "31/50 269" "3/5 290" >> out/d3y_sweep.txt`), item 5 guard (vv/guard.py, written, not run).
- LOC scan: see the final line below.
- LOC scan DONE: 4709 points (n=240..4000 every n, 4010..13470 step 10, 13479) at M=ceil(0.6 n^2), REF-2 loc.c: all pass, min slack 19 at n=240.
