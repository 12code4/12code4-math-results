Ancillary files for "Erdos Problem #708: h <= 2n whenever max A >= n^2/2" (J. Hernandez).
Licence: CC BY 4.0 for the paper, MIT for the code.

part1/          Programs and outputs for Part I (M >= n^2) and Appendix A (n <= 14); see part1/README.txt.
part2_src/      Programs for Part II (c n^2 <= M < n^2): the work-list builders (worklist*.py,
                worklist_bridge.py), the certificates cert.c (below_n0/pilot090/), cert2.c and cert2g.c
                (band055/), the reference implementation ref.py (below_n0/pilot090/), the drivers and
                verifiers (drive*.sh, verify*.sh), and the row and threshold scripts used in the band tables.
part2_results/  Run records for the runs in Table "Runs" of Part II: for each run a README with range,
                method, machines and times, the wall-time logs, the verification output, and the SHA-256
                hashes of the raw outputs. The raw outputs (several GB) are not included; they can be
                regenerated with the drivers from the work lists, which the worklist scripts rebuild exactly
                (their hashes are in the READMEs).

All computation uses exact integer arithmetic. Paths of the form /path/to/... must be set to the local
checkout before a script is run. Labels such as "Entry 289" or "S40" refer to the author's lab notes.

Layout of part2_src/: one directory per lab-note theorem or row group. thm1/–thm15/ hold the checkers of the lab notes' Theorems 1–15 (thm10/: rows D1, D2c; thm12/: Lemma BB and K5 searches; thm14/: h17.py and ref17.py for D3k3, D4k3, D4; thm15/: D1L, D2cL); band050/, band055/, band070/, below23/, below_n0/, bridge/: work lists, drivers and certificates per band; half/, d4low/, d4l/, lower060/, lever050/, vvstar/, xv6low/, d2n5j/, cntlow/, hs4/, s22/, gsdemand/, shared/: row checkers (checker A and checker B) cited in Appendices B–I; d1l_d2cl_B/: checker B for rows D1L and D2cL on every n (records in part2_results/d1l_d2cl_B/); below4n2/: the per-set Lemma P certificate and adversarial searches for gap-smooth sets with M < 4n^2 (lab notes, Entry 218); referee_*/, checker_cov/, checker_drafts/: referees' independent programs; airtight_checker/, airtight_supp/: the programs of the final audit of December 6 (records in part2_results/airtight_*/); the top-level gs.py (GS(M; r) by definition) and gscore.py (primes, factoring and GS helpers) are shared modules imported by the scripts in the directories. In comments and READMEs, src/hall_dec3/X and results/hall_dec3/X mean part2_src/X and part2_results/X; notes/*.md, "JOURNAL", "Entry N", "Sn" and "Qn" refer to the author's lab notes, which are not public.

Added in version 2: part2_src/bridge050/ (work list, batches, driver and coverage check for the infeasible M of
the strip n^2/2 <= M < 0.55 n^2), part2_src/referee_bridge050/ (the independent check of that run) and
part2_results/bridge050/ (its run records, including the raw outputs; see part2_results/bridge050/README.txt).

Added in version 3: mb12/ (programs and outputs for Part III) and n15/ (a check of the proposition on n = 15 in Appendix A).
