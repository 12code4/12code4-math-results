# Rerunning the checks

Python 3.11 or later with the packages in `requirements.txt` (`python3 -m pip install -r requirements.txt`).
Run each command from the folder named. Times are for one processor core.

## Proposition 3 (certificates d = 2..12) and the all-d argument (Theorems 1 and 2)

    cd src/check2 && sh run_all.sh                 # about 5 min: certificates, slot-set lemma, Lemma T,
                                                   # Lemma C (Sturm), Taylor coefficients, circle bound, d = 2..600
    cd src/referee_fresh && sh run_all.sh          # second implementation (fresh referee R1)
    cd src/referee2 && sh run_all.sh               # third implementation (referee R2)

## Proposition (window bounds)

    cd src/window_check && python3 verify_cert.py ../../results/window-check-cert-d3.json.gz    # d = 3, 1/x = 9.26197
    cd src/window_n_check && python3 verify_cert.py ../../results/window-n-cert-d4.json.gz      # d = 4, 1/x = 14.3944
    cd src/referee_window_n && python3 verify_ref.py 4 ../../results/window-n-cert-d4.json.gz   # d = 4, referee's own types
    cd src/window_n_check && python3 verify_cert1.py ../../results/window-n1-cert-d5.json.gz    # d = 5, 1/x = 19.6531
    cd src/window_n_check && python3 verify_cert1.py ../../results/window-n1-cert-d5.json.gz corrupt   # must say INVALID

## Independent audit of 8 December 2026 (own code, no imports from src/)

    cd audit-2026-12-08 && python3 brute.py 3 9          # slot-set lemma and window/N/N1 rules on all polycubes, d = 3, n <= 9
    cd audit-2026-12-08 && python3 propcert.py           # Proposition 3 certificates, d = 2..12
    cd audit-2026-12-08 && python3 wincert.py ../results/window-check-cert-d3.json.gz window
    cd audit-2026-12-08 && python3 wincert.py ../results/window-n-cert-d4.json.gz N
    cd audit-2026-12-08 && python3 wincert.py ../results/window-n1-cert-d5.json.gz N1     # about 30 min
    cd audit-2026-12-08 && python3 uniform_check.py      # Taylor coefficients, Lemma C, d = 2..400, real axis
    cd audit-2026-12-08 && python3 uniform_check.py M    # circle bound M_3 <= 15

The logs of every run are in `results/` and `audit-2026-12-08/logs/`. `SHA256SUMS` lists every file.

## Corollary 3 (lambda_d <= (2d-3)e + 7e/(5d), every d >= 2)

    python3 src/assemble_7_5.py                      # < 1 s: assembles the d = 2, 3 window certificates, the d = 4..12 certificates and Theorem 2
    cd src/window_check && python3 verify_cert.py ../../results/window-check-cert-d2.json.gz   # d = 2 window certificate, 1/x = 4.61004
    cd audit-2026-12-08 && python3 wincert.py ../results/window-check-cert-d2.json.gz window  # same certificate, audit program

## Site percolation (Section 7 of the paper: Theorem 17, Corollary 18)

    cd src/percolation && python3 verify_thmA.py          # ~1 min: Taylor coefficients (two programs), circle bounds, d <= 200, Corollary for d <= 40
    python3 src/percolation/corB_prime.py            # < 1 s: Corollary 18 (29/20 every d; 23/20, 57/50 for large d), Arb balls + exact tails
    python3 src/percolation/corB_prime_iv.py         # < 1 s: same ranges and tails, second program (mpmath intervals)
    cd src/percolation && python3 brute_node.py 4 9/5 2   # node inequality by brute force (also d = 2, 3)
    cd audit-2026-12-08/percolation-referee-i24div && python3 site_thmA_ref.py     # referee: own series and per-d balls
    cd audit-2026-12-08/percolation-referee-section && python3 taylor.py && python3 perd.py && python3 cor.py   # second referee
