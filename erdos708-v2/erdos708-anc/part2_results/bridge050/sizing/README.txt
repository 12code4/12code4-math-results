Inputs and sizing for the bridge050 work lists.

thr050.tsv          per n: the row thresholds thr_k(n) in the strip n^2/2 <= M < 0.55 n^2 (input to
                    worklist_bridge050.py; the same file as for the feasible-M runs of band050).
lists_SHA256SUMS.txt  sha256 of the lists: bridge050_OV.tsv (903,178 cells, 101 <= n <= 495, with Lemma OV),
                    bridge050_noOV.tsv (1,610,426 cells, without Lemma OV; not run), bridge050_n15_100.tsv
                    (9,729 cells) and thr050.tsv.
per_n_101_596.tsv   cells per n in both lists.
pilot_OV.tsv, pilot_o*.txt, calib*.  every 2000th line of bridge050_OV (452 cells) run before the main run,
                    and 28 feasible cells of the band050 run rerun on the same machine (identical lines).
The lists are rebuilt by
  python3 part2_src/bridge050/worklist_bridge050.py thr050.tsv part2_results/lever050/cntlev_400_596.tsv \
      work050.tsv work050L.tsv bridge050_noOV.tsv bridge050_OV.tsv 101 596
with work050.tsv and work050L.tsv from the band050 work-list scripts; the script checks that the feasible
complement with nonzero mask equals work050.tsv (and, with Lemma OV, work050L.tsv) line by line.
