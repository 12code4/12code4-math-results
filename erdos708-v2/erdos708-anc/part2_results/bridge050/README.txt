Run records: infeasible M in the strip n^2/2 <= M < 0.55 n^2 (Table "Runs" of Part II, last row;
proof of Theorem 1.6).

Range. Every (n, M) with 15 <= n <= 495, n^2/2 <= M < 0.55 n^2 and M not in GS(M; 2n-2) at which some
type is left open by the rows (mask bit k set iff M < thr_k(n); bits 1 X6, 2 XV, 4 D1, 8 D2c, 16 D2n,
32 CNT; CNT thresholds lowered by Lemma OV for 400 <= n <= 596). For 496 <= n <= 596 no cell is open.
  bridge050_OV list (101 <= n <= 495): 903,178 cells, sha256
    cb5a5482563135c0f250bfc022fae6d95f5513222f61318af4f18a72aa4140e5
  bridge050_n15_100 list (15 <= n <= 100): 9,729 cells, sha256
    afeccf0b7118d4163a6b83403243b68e75038ed1fea07ad63af7f3efc5c619de
The lists are rebuilt exactly by part2_src/bridge050/worklist_bridge050.py from sizing/thr050.tsv and the
band050 inputs (see sizing/README.txt). The 903,178 cells are split into 71 batches b000-b070
(batches/bNNN.tsv.gz, smallest n first, made by make_batches050.py); their concatenation is the list above.

Method. cert2g (part2_src/band055/cert2g.c, the same source as for the feasible-M runs, sha256 prefix
732952f1b344fa1ccc4aee8f202102fb), exact integer arithmetic. A cell passes when its output line has X = 0.
Driver part2_src/bridge050/pc_batch.sh (one batch, resumable pieces); cloud_run.sh runs a range of batches.

Machines and times (December 7-9, 2026; summed per-cell times):
  cloud/   cloud machine 1, 4 cores, gcc -O2, binary hash 1bfb9f5fc661bf13: 13 batches, 67.7 core-h
  cloud2/  cloud machine 2, 4 cores, same build:                            33 batches, 142.4 core-h
  cloud3/  cloud machine 3, 4 cores, same build:                            23 batches, 110.2 core-h
  pc/      desktop computer, 8 processes, MSVC build a423b8f316f1d815:      2 batches (b012, b013), 10.0 core-h
  Total 1,189,248 s = 330.3 core-h for the 903,178 cells; the 9,729 cells with n <= 100 took about one
  core-minute (checks/n15_100_out.txt.gz).
Host names in the summary.txt files were replaced by "vm" (cloud) and "desktop" (pc).

Contents of each batch folder: o<k>.txt.gz (cert2g output of piece k, one line per cell), o<k>.err (stderr,
empty), o<k>.rc (exit code, 0), summary.txt (START and END lines: cells, processes, pieces, build hash,
wall time, and the checks keys=equal X_pos_lines=0 fails_lines=0 rcs=0 err_bytes=0). ledger.tsv in each
machine folder lists the batches it finished. MANIFEST.tsv lists every batch with its machine.

Result. X = 0 at every one of the 903,178 cells. For n <= 100, X = 0 at every cell except n = 15,
M in {113, 115, 116, 118, 119} (the exceptions of Theorem 1.6).

Verification.
  checks/coverage_final/: output of part2_src/bridge050/coverage_check.py (run from the top directory of
    these ancillary files: python3 part2_src/bridge050/coverage_check.py OUTDIR). It checks that the batch
    lists concatenate to the list above, that each batch has exactly one output folder with rc 0, empty
    stderr, well-formed lines and X = 0 on every line, that the output keys equal the batch list, and that
    every cell has exactly one output line (exact cover). coverage_by_batch.tsv gives per batch the list
    sha256 and a sha256 of the sorted output lines with the timing field removed. Result: PASS.
  The MSVC and gcc builds give identical lines (timing field removed) on 10,807 shared cells.
  checks/checks_OV.tsv, checks_out.txt.gz: 1,078 boundary and slowest cells run before the main run.
  checks/mutants/: cert2g with the demand inflated by MUT inside the test (cert2g_mut.c); MUT = 0
    reproduces cert2g byte for byte; MUT = n gives X > 0 at 72 of 111 cells.
  checks/referee/: an independent check (separate programs): enum_ref.py rebuilds the work list from the
    definitions and compares it line by line with the 71 batch lists; feas_cover_ref.py checks the
    feasible side against the v1 run keys; resample_ref.py reruns 2,343 seeded cells over all 71 batches
    and all four machines, and all 9,729 cells with n <= 100 (0 mismatches, timing field removed);
    falsify_ref.py searches for violators at random; mut_ref.sh builds 17 mutants of cert2g.
  checks/fcheck_sample/, checks/fcheck_resample/: a second certifier, fcheck.cpp
    (part2_src/referee_bridge050/; written from the statement of the certificate in Part II without the
    source of cert2g; its own prune rule, every antichain pair scanned, minimum cuts at searched (theta, eta);
    the copy here differs from the source that was run, sha256 7599d7036f939038..., only in the comment on
    line 3). A pass of fcheck is a certificate on its own. fcheck_sample: 2,733 cells chosen before the main
    run (boundary cells, 4 random cells per n, the 1,078 check cells, 78 cells at 496 <= n <= 596); all pass,
    and on the 1,078 common cells |G+|, the numbers of small and big values and the verdict equal cert2g's.
    fcheck_resample (December 9, after the main run): 29,089 cells, namely every cell with 101 <= n <= 140
    (17,230), every cell with n <= 100 (9,729) and 30 seeded-random cells from each of the 71 batches outside
    the earlier sample (2,130); compared with the stored cert2g lines by fcheck_resample.py (compare.txt):
    0 mismatches; fcheck passes every cell except the five n = 15 cells, where cert2g also has X > 0.
    6.2 core-h on a 4-core cloud machine; the run was interrupted by a restart of the machine after 29,079
    cells and the last 10 cells were run afterwards (out_r*.txt).
