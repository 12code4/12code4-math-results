# Referee 284-B-R data
- `sample_sets.txt.xz`: 6,476 Part B leftover sets (up to 15 random per M with leftovers, seed 2841, plus the 300 with the largest node counts in partB/sets).
- `askref_sample_T12.txt.xz`: `askref.py 12 3000000` on them: 6,476 OK.
- Exact-h brute force (seeds 41-44): 98 sets, 31 with n = 9, 58,702 windows, 0 violations, 0 disagreements.
- Lemma C comparison: askgame 12 on all 6,487 Lemma C stage-1.6 OK sets: 6,487 OK; lcv (6561e82 rules, cap 300,000) on 60 Part B sets: 60 capped.
