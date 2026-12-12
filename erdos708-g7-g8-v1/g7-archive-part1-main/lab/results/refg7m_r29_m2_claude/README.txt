Referee R29 of Entry 161 (Theorem F2, the refined g(7) frontier), machine 2 ("cloud container 2, 4 cores, shared"; 1 core used),
2026-11-27. Note: problems/erdos-708/notes/review-g7front2-m2-claude.md. Code: src/refg7m_*_m2_claude.* (checker
refg7m_exact_m2_claude.c unchanged since Entry 159; refg7m_pool/enum/fcheck new, commit 7bfab96, unchanged since).
Build: gcc -O2 -o refg7m_exact_m2_claude src/refg7m_exact_m2_claude.c   (likewise refg7m_enum, refg7m_fcheck)

prod_klines_part{1,2,3}.txt.gz   every K line of results/g7f/front2/prod.cert.txt.gz with 92 <= M0 <= 98 (6,576 lines; the 310 lines
    with M0 = 99 were not run), random order (seed 29), each decided "max over windows of length M0 of h(core) <= t" by the
    exact checker, node cap 3e7.  Format: "<K id> OK|FAIL|CAP M <M0> T <t> p^e ... nodes N time S".  Input order checked
    against the certificate line by line (6,576/6,576).  Result: 6,576 OK, 0 FAIL, 0 CAP; 4,455 s CPU (max 329 s, 5.1e6 nodes);
    three runs of <= 29 min: 2026-11-27 02:44-03:13, 03:25-03:54, 03:56-04:14 UTC.
frontier_cover_92_98.txt   every composite M in [92, 98]: all sets of A(M) enumerated (own code), exact Pareto maxima of the fine
    vectors (P_F = 23) = the F-line vectors of prod.cert at every M; each maximum certified directly from the K lines of
    strip main.cert + front2 prod.cert (M0 <= M) at P0 = 11/17/23: 0 uncovered (~48 s wall). Plus the residue-set
    cross-check at M = 94 (stage 1 = refereed g7f_enum; coverage = refg7m_cover_m2_claude.py): 0 uncovered.
val_frontier_8_89.txt   the same for every composite M in [8, 89] against val.cert (fresh cache; val K lines only): frontier
    identical at all 58 M with nonempty A(M) (520,819 points), 0 uncovered; 104 s wall, 2026-11-27 03:55 UTC.
val_klines_sample.txt.gz   3,000 K lines of val.cert drawn uniformly at random (seed 2929) out of 30,228, decided as above: 3,000 OK
    (304 s CPU, 2026-11-27 04:14-04:20 UTC).
val_klines_rest_part{1,2}.txt.gz   the other 27,228 val K lines (id order), same method: all OK; two runs 04:20-04:49, 04:49-05:16 UTC.
    Val total: 30,228 OK, 0 FAIL, 0 CAP, 3,602 s CPU (max 105 s, 2.5e6 nodes); includes the 585 lines with M0 = 90 of the aborted M = 90.
