Referee of Entry 150 (g(7) lane A), machine 2 ("cloud container 2, 4 cores, shared"; 1 core used).
Note: problems/erdos-708/notes/review-g7range-m2-claude.md.  Code: src/refg7m_*_m2_claude.*,
at the commit that adds this file (checker source unchanged since the runs below).
Build: gcc -O2 -o refg7m_exact_m2_claude src/refg7m_exact_m2_claude.c

klines_redecided.txt.gz   all 25,375 K lines of results/g7f/strip/main.cert.txt.gz (ids 0..25374, M0 14..91),
    in random order (seed 2026), each decided "max over windows of length M0 of h(core) <= t" by the
    independent exact checker, node cap 3e7.  Format: "<K id> OK|FAIL|CAP M <M0> T <t> p^e ... nodes N time S".
    Result: 25,375 OK, 0 FAIL, 0 CAP; 3,571 s CPU (max 81.9 s per query); three runs of <= 29 min,
    2026-11-27 00:49-02:16 UTC.
cover_62_91.txt   coverage of every residue set for every composite M in 63..91 straight from the K lines
    (refg7m_cover_m2_claude.py; stage 1 = authors' refereed g7f_enum --keepS, census line printed first).
    M = 62 and 74 were run the same way separately: 3,911 / 878 distinct and 665 / 307 distinct, 0 uncovered.
    Total 62..91: 8,322,864 residue sets, 553,343 distinct products, 0 uncovered.  ~16 min wall.
front60_redecided.txt   Theorem F at M = 60: the 1,436 frontier points (recomputed by enumerating all
    3,262,623 sets of A(60) with refg7m_front_m2_claude.py; identical to g7f_front.frontier(60, 11)),
    each decided by the independent checker: 1,436 OK, 18 s.
val_brute_tiny.txt   270 random tiny demands, "max M p e ...<TAB>H by brute force" (refg7m_brute_m2_claude.py);
    the checker agrees on 270/270 (also with --nodom), decide mode OK at H and FAIL at H-1 on all.
val_entry102_588.txt.gz   588 7-sets with max A <= 24 from results/review-g7/brute7_8_24.txt.gz
    (all 120 with max h = 8, 150 each with 7, 6, 5, all 18 with 4): input, Entry 102 value, set, checker
    output; 588/588 equal.
samples_63_77_85_88_91.tar.gz   end-to-end sampled check (refg7m_sample_m2_claude.py, seed = M, 2026-11-27):
    for M = 63, 77, 85, 88, 91, 150 sets drawn from R(M) ('res') and 150 sets satisfying only Lemma A (a),
    (b), (e) and NOT in R(M) ('out', i.e. removed by the stage-1 filters L3/L4); each certified via Lemma PD
    at P0 = 11, else 17, else the full product, every query decided by the independent checker (no K/V
    lines, no g7f_window).  1,500 / 1,500 certified (1,496 at P0 = 11, 4 at P0 = 17); a few minutes in all.
    The M = 77 file smp77.P0.in came from an earlier driver bug (it re-listed sets already certified); that
    run was killed by a container restart, and its verdict uses the fixed 'next'/'sum' modes.
