# R = 3 certificate, order [5,1,0,2,4,3]: lambda_hex <= 5.4855

- Spec `R3_best.spec` (sha256 b2bbdcf893f4d7460e8a9d6706a19bdde1b0c982e9e8293141cb10733d8c55f8):
  W = B_3 (37 cells, hex distance <= 3, listed in the spec; bit i = i-th listed cell), node frame with
  parent at d_3 = (-1,0), d_0=(1,0), d_1=(1,-1), d_2=(0,-1), d_3=(-1,0), d_4=(-1,1), d_5=(0,1).
  Non-root order [5,1,0,2,4,3] (i.e. d_{-1}, d_1, d_0; d_2, d_4, d_3 are always already tested),
  root order [0,1,2,3,4,5], root window = W in the absolute frame. Exit region = W moved to the child
  frame ∩ W (rotation invariant for B_3, so one exit region).
- System: 33,432 types, 317,952 Y-variables; factored chain system 1,274,157 Q-variables,
  10,002,751 Q-terms, 471,423 Y-terms (chain states keep only bits that can still matter; lossless).
- Critical growth 1/x* = 5.4854748 [verified numerically, float64: Newton-GMRES fixed points and ARPACK
  spectral radius rho at 1/x = 5.4886, 5.4856, 5.48550240, 5.48548045, 5.48547598 (rho = 0.99968);
  secant on (1-rho)^2 -> 1/x* = 5.485474846].
- Certificate `cert_R3_best_5.4855.txt` (sha256 1accb00cbf905df90285471cc983a3bfc4fdb62a40c62062f6ac865266f2d577):
  x0 = 2000/10971 = 1/5.4855 exactly; y = fixed point at 1/x1 = 5.485475975, rounded up, y = num/2^100.
  Exact check: VALID, 0 failures, worst ratio x0*F_v(y)/y_v = 0.9999956202 (expected slack 4.38e-6),
  root y = 8.610075, y in [3.6e-13, 8.61]. => lambda_hex <= 5.4855 [verified, exact].
- Format: header `x0 A/B`, `K 100`, `NY n`; per Y-variable `S X o num` (hex masks: entry state, exit
  region (0 = root), exit state; decimal numerator).
- Check: `cd src && gcc -O2 -fopenmp -DWGRAM_MAIN -o wgram wgram.c && ./wgram ../results/R3_best.spec ../results/cert_R3_best_5.4855.txt`
  (rebuilds the closure; every Y-variable must have a value; DAG check of the x-free chain dependencies;
  chain values computed bottom-up with upward-rounded 256-bit products so each is >= its exact chain
  sum; B*num_v >= A*sum exactly for every Y-variable; by induction along the DAG this gives the
  expanded Y-only inequalities, and the supersolution lemma applies).
- Negative tests: x0 = 1/5.4854 with the same y -> INVALID on all variables; one value lowered by 0.1% -> INVALID.
- Runtime / machine: cloud VM, 4 cores (Intel Xeon 2.1 GHz), 15 GB RAM. Build 5.5 s; critical-point
  location + certificate 290 s (4 threads); exact check 6.0 s single-threaded; max RSS 0.44 GB.
  Log: `results/logs/cert_R3_best_5.4855.log`. Code: `src/wgram.c`, `src/wgram.py`, `src/crit_cert.py`.
- Earlier K=40 attempt failed (y values down to 3.6e-13 lose relative precision at 2^-40);
  the checker now takes 128-bit numerators (K <= 104).
