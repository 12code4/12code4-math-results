# Eulerian orientations of Z^4: programs and certificates (Section 7 of version 3)

Accompanies "Certified bounds for the ice model on Z^3 and Z^4", version 3 (Juan Hernandez). Code: MIT licence (LICENSE). Text: CC BY 4.0.

Main result: W_4 <= 4.4617572824, from the layer transfer matrix of Lambda = <(19,0,0),(3,1,0),(7,0,1)> (layer C_19(1,3,7), 2^19 states).

- `notes/cover-4d.md`: the quotient lemma and the transfer-matrix theorem in every dimension (Section 7 of the paper).
- `src/`: first program (`ice_tm.c`, `ice_tm2.c` with split runs, directed rounding in `certify` mode), lattice enumeration, power iteration (`piter.py`), certificate driver (`cert.py`), Lemma checks on small tori (`lemmaC.py`, `eo_dp.py`), brute-force tests (`brute.py`).
- `check/progB/`: second program, exact (residues modulo two moduli, Chinese remainder theorem), with its own planner and tests; see its README.
- `referee/`: third program, written separately (exact numpy sweep over all 2^19 states, `cert19.py`, `finalize19.py`), its tests of the theory (`test_theory.py`) and its report.
- `results/cert/<tag>.txt`: edge list and site numbering of each layer; `<tag>.final.txt` exact output of the second program; `<tag>.A.txt` output of the first program.
- Test vectors (uint64, 2^n entries, index sum_s a_s 2^(n-1-s) in the site numbering of `<tag>.txt`) are separate files in this record: `ice-z4-vector-19_3_1_7_0_1.u64.gz` (Theorem 13), `ice-z4-vector-19_3_1_5_0_1.u64.gz`, and `ice-z4-vectors-n17.zip`.
- `JOURNAL.md`: lab journal of the computation.

Rerun the main certificate (third program):
    zcat ice-z4-vector-19_3_1_7_0_1.u64.gz > V19.u64
    cd referee/scripts && python3 cert19.py all && python3 finalize19.py
