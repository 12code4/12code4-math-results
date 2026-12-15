# Referee 284-B-R: Lemma ASK (ask game)

- `askref.py T [node_limit] < sets` — independent ask game written from the statement of Lemma ASK (note §1). OK is a proof; NO / LIMIT prove nothing. T = 0 prints the least winning T.
- `ask_exact_test.py SEED ITERS MMAX ASKGAME ASKREF` — game value from both programs, then exact h over many windows (`exh_lib.py`, copied from referee-coinc/exact_h_test.py).
- Results: `results/g9-g11/twoband/referee-284B-R/` (6,476 sampled sets and askref's verdicts at T = 12). See JOURNAL Entry 284-B-R.
