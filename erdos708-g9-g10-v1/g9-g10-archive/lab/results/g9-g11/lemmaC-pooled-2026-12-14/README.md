# Lemma C on the pooled Lemma-P residual sets (Entry 287, PROVISIONAL until Lemma C is refereed)
Input: 7,665 distinct NO sets from every out15 file pushed on claude/* branches by 10:05 UTC Dec 14 (M 539–4,9xx).
Program: src/g9g11/coinc_cert_claude.c at d92d019c (T = 12; rule 2, then rule 1), 4 jobs, cloud VM (4 cores), about 60 min.
Result: 7,174 certified (64 of them with a state cap hit, which only makes the game pessimistic), 491 left, 0 errors.
left_after_lemmaC.txt: the 491 sets still open ("L M a1..a9"), 88 distinct M; by band 0–999: 29, 1000s: 80, 2000s: 148,
3000s: 210, 4000s: 24. These still need hbox9k or another certificate.

## Entry 288: three processing orders
The 491 sets above, rerun with coinc_cert_claude.c trying orders 0, 1, 4 (each rule 2 then rule 1): 416 certified (307 by
order 1, 109 by order 4), 75 left (left_after_orders.txt). All 416 re-checked by the referee's lcv (same three orders):
identical M and value on every set. lcv play (real windows, 150 per set, seed 11) on 24 of them: 3,600 windows, 0 failures.

## Entry 289: named-types rule
The 75 sets of left_after_orders.txt: all 75 certified by coinc_cert_claude.c with the named-types rule (ORD 0 suffices,
84 s in all), and lcv (same rule) agrees; lcv play, 100 real windows per set (seed 5): 7,500 windows, 0 failures
(lcv_play_75_named.txt). hbox75/: exact hbox9k verdicts on the same 75 (no time cap, 4 at a time, started 11:39 UTC),
one file per set as it finishes (queue.tsv gives the ids).
