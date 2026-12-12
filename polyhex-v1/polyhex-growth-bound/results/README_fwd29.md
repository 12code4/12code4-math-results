# fwd29 window certificates (program: src/wgram.c, src/cert_wgram.py)

Window W (29 cells, node frame, parent at d_3=(-1,0), axial coords): B(2) plus the cells at hex
distance exactly 3 with a >= 1 or a+b >= 2: (-1,3) (0,3) (1,-3) (1,2) (2,-3) (2,1) (3,-3) (3,-2) (3,-1) (3,0).
Root uses the same W in the absolute frame. Exit region of a child at slot d_k: rho^{-k}(W - d_k) ∩ W
(slot-dependent, lossless), so a non-root type is (entry state, exit region).

| file | order (non-root) | 1/x* (float) | x0 | worst ratio | sha256 |
|---|---|---|---|---|---|
| cert_fwd29_paper_5.6334.txt | [5,0,1,2,4,3] (paper) | 5.633335583 | 5000/28167 | 0.9999942829 | 547a7176b5f3ba29318a24e5773ec0910d56ccdb37376263b94dd8583e8dd863 |
| cert_fwd29_best_5.6334.txt  | [5,1,0,2,4,3] | 5.631553511 | 5000/28167 | 0.9998360860 | 60e2fbd90de746c3544152f8b2119139ecc7e54d53b17b514d6ea0b1aa197d52 |
| cert_fwd29_best_5.6316.txt  | [5,1,0,2,4,3] | 5.631553511 | 2500/14079 | 0.9999958729 | de6a0aa09abb15dc23662e85d88dc2fceef46d3ac10ff7f7b746ac5c181fb066 |

Specs: fwd29_paper.spec (sha256 0c73c5f7...a31671), fwd29_best.spec (sha256 3302cff8...db15); root order 0..5.
Systems: paper order 442 types, 3189 Y-vars, 12650 chain vars; best order 512 types, 3468 Y-vars, 14039 chain vars.
Root series g(1..10): paper [1,6,33,176,930,4884,25575,133823,700626,3673020];
best [1,6,33,176,930,4884,25575,133823,700609,3672716] (both >= n*A(n)).

Format: header "x0 A/B", "K 40", "NY n"; then per Y-variable "S X o num" (hex masks over the spec's
cell list, bit i = i-th listed cell: entry state, exit region (0 = root), exit state); y = num/2^40.

Check: cd src && gcc -O2 -fopenmp -DWGRAM_MAIN -o wgram wgram.c && ./wgram ../results/fwd29_paper.spec ../results/cert_fwd29_paper_5.6334.txt
The checker rebuilds the closure, requires a value for every Y-variable, verifies the x-free chain
dependencies form a DAG, computes each chain variable bottom-up as a sum of upward-rounded terms
(exact __int128 integers), and checks B*num_v >= A*sum for every Y-variable (exact).
Negative tests pass (tighter x0 -> INVALID; halved value -> INVALID; missing variable -> rejected).
Runtime: build < 0.1 s, check < 0.1 s, critical-value bisection 10-65 s; cloud VM, 4 cores (1 thread used), 2026-12-04.
C builder's expanded Y-only systems equal gram_ref.py's (independent Python builder) for both specs.
