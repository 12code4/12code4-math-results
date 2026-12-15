# Code and certificates for "Strong spatial mixing for the hard-core model on the Archimedean lattices and on Z^3, ..., Z^6" (version 3)

Juan Hernandez (Independent researcher with 12code4), 2026.

This archive holds the paper and what a reader needs to reproduce its certificates: Z^3 to Z^6 (Theorem C, version 2, described in the next section), and Z², the honeycomb and the triangular lattice (Theorem A of the paper) and eight further Archimedean lattices (Theorem B, Section 8 of the paper, added 2026-12-05). Each certificate is an exact check, in unsigned 128-bit integers, that 2^20 · P_deg(s) · (M′x)_s ≤ (2^20 − 1) · 2^40 · x_s on every non-root state s of the covering automaton, where P_d/2^40 is a rigorous upper bound for the per-node factor α(d).

| lattice | pruning rule (rank string) | memory | λ | q | P_1, P_2, … | states | max ratio |
|---|---|---|---|---|---|---|---|
| Z² | 201 (straight > right > left) | k = 26 | 51/20 | 8059/5000 | 424009119343, 452308086358, 452366100622 (root row: P_4 = P_3) | 93,605,397 | 0.99975 |
| honeycomb | 01 | K = 30 | 1031/200 | 14201/10000 | 599317316963, 599329303310 (root row: P_3 = P_2) | 9,037,594 per root (11,915,750 with both roots) | 0.99994 |
| triangular | 03421 | K = 18 | 29/20 | 69/40 | 298285227361, 328736044292, 335346695402, 335704208807 (= P_4 = P_5; root row: P_6 = P_5) | 72,575,575 | 0.99966 |
| kagome | 021 | K = 24 | 78/25 | 8/5 | 463731042915, 495685573664, 495937387911 (= P_4, root row) | 37,960,467 | 0.99983 |
| 4.8² | 01 | K = 32 | 117/20 | 141/100 | 623348528284, 623409339589 (= P_3, root row) | 26,604,008 | 0.99967 |
| 3.12² | 01 | K = 40 | 37/4 | 1373/1000 | 705526185078, 705761756151 (= P_3, root row) | 52,510,896 | 0.99994 |
| 3.4.6.4 | 021 | K = 24 | 371/125 | 8/5 | 454607047268, 484979343565 (= P_3 = P_4; P_4 root row) | 105,768,342 | 0.99980 |
| 4.6.12 | 01 | K = 32 | 613/100 | 703/500 | 632164070081, 632167603847 (= P_3, root row) | 51,914,556 | 0.99959 |
| 3⁴.6 | 1230 | K = 19 | 2 | 131/80 | 374039791511, 400211936796, 401331819538 (= P_4 = P_5; P_5 root row) | 71,116,926 | 0.99856 |
| 3³.4² | 0321 | K = 20 | 47/25 | 17/10 | 348113623849, 382596613214, 389324762976 (= P_4 = P_5; P_5 root row) | 97,004,868 | 0.99993 |
| 3².4.3.4 | 0321 | K = 19 | 3737/2000 | 17/10 | 347044366675, 381338745811, 388008978809 (= P_4 = P_5; P_5 root row) | 86,425,796 | 0.99992 |

On the Archimedean lattices (and on the triangular lattice) P_d for d ≥ 2 is the rigorous bound for max_{k≤d} ξ_q(k) times 1 + 2·10⁻⁵, rounded up; the slack gives the branch and bound of `sym_check.py` room to close.


## Version 3 (December 2026): weighted criteria on Z^3 to Z^6

Version 3 raises the Z^3 value of Theorem C to every λ ≤ 47707/50000 = 0.95414 and the Z^4, Z^5 and Z^6 values to λ ≤ 0.559, λ ≤ 0.3928 and λ ≤ 0.3032, using weighted sup-potential criteria (Sections 10 and 11 of the paper) on the same covering automata as version 2. Everything from versions 1 and 2 below is unchanged; `paper/` was replaced and `code/weighted/` and `logs/weighted/` were added.

| certificate | criterion | automaton | λ | max ratio (program 1 / program 2) |
|---|---|---|---|---|
| Z^3 (Theorem C) | three levels (Theorem W3) | rule B, K = 16, 4,520,222 states | 47707/50000 | 0.999989590 / 0.999989566 |
| Z^3 (Proposition) | two levels (Theorem W2) | rule B, K = 18, 63,450,713 states | 1901/2000 | 0.999852760 / 0.999852735 |
| Z^3 | one level (Theorem W) | rule B, K = 18 | 47/50 | 0.999449019 / 0.999444030 |
| Z^4 (Theorem C) | two levels on an interval (Theorem W2-I) | K = 16, 57,807,058 states | [139/250, 559/1000] | 0.999941911 / 0.999941910 (`logs/weighted/zd-two-level-interval/z4/`) |
| Z^5 (Theorem C) | two levels on an interval (Theorem W2-I) | K = 14 | [783/2000, 491/1250] | see `logs/weighted/zd-two-level-interval/` |
| Z^6 (Theorem C) | two levels on an interval (Theorem W2-I) | K = 14 | [121/400, 379/1250] | see `logs/weighted/zd-two-level-interval/` |

Each certificate is checked by two independently written programs in directed-rounding double arithmetic, with tables of the one-variable functions computed in ball arithmetic. The automata are built by `code/production/pt_kill3r.c` (Z^3) and `pt_kill3d.c` (Z^d) as in version 2.

- `code/weighted/z3-one-level/`: `supcert.c` (integer check), `supcert_eig.c` (vector), `supcert_tables.py`; second program `iwcheck.c` with `tables.py`.
- `code/weighted/z3-two-level/`: `two_eig.c` (vector, also three levels with LEVELS=3), `w2cert.c` with `tuv_tables.py` and `tables.py` (from `z3-one-level/`); second program `w2check.c`.
- `code/weighted/z3-three-level/`: `w3cert.c`; second program `w3check.c` with `test_prims.py`, `brute_phi3.py`.
- `code/weighted/zd-two-level-interval/`: `two_eig_zd.c`, `w2cert_zd.c` (option `W2Z_RANGE` checks a range of states; the Z^4 run used 8 contiguous ranges, merged in `z4/merge_lead.txt`), `tuv_tables_zd.py`, `check_tuv_header.py`; second program `w2check_zd.c` with `brute_interval.py`.
- `logs/weighted/*/`: run logs, commands and SHA-256 of the automata, vectors and tables (`README.md` in each folder). The automata (up to 1.7 GB) and vectors (up to 0.5 GB) are not included; they are rebuilt by the commands given there and identified by their hashes.

## Version 2 (December 2026): Z^3, Z^4, Z^5, Z^6

Version 2 adds Theorem C (Section 9 of the paper): strong spatial mixing on Z^3 for every λ ≤ 15/16, on Z^4 for λ ≤ 0.556, on Z^5 for λ ≤ 0.3915 and on Z^6 for λ ≤ 0.3025. Everything from version 1 below (Theorems A and B, their code, logs and records) is unchanged; only `paper/` was replaced.

| lattice | rank string (KILLRD: turn block, straight block) | K | λ | q | states | max ratio | control (fails) |
|---|---|---|---|---|---|---|---|
| Z^3 | `9 7 1 3 5 4  9 5 7 1 3 0 0` | 18 | 15/16 | 179/100 | 63,450,713 | 0.999387 | 0.939 |
| Z^4 | `9 0 1 6 2 3 4 5  9 0 1 5 6 2 3 4 0` | 16 | 139/250 | 93/50 | 57,807,058 | 0.999807 | 0.5565 |
| Z^5 | `9 0 1 7 8 2 3 4 5 6  9 0 1 7 8 2 6 3 4 5 0` | 14 | 783/2000 | 19/10 | 3,964,560 | 0.998968 | 0.3925 |
| Z^6 | `19 0 10 9 1 2 8 3 4 5 6 7  19 0 10 8 9 1 7 2 3 4 5 6 0` | 14 | 121/400 | 48/25 | 4,360,800 | 0.998697 | 0.3035 |

The P_d values are in the paper (Section 9) and in `logs/zd/z3-recency/k18/pvals-15_16.txt` and `logs/zd/z4-z6-recency/Pz*.txt`.

New in version 2:
- `code/production/pt_kill3d.c` builds the covering automaton of the recency rule on Z^d (for d = 3 it is `pt_kill3r.c`, also included); `w_check.c` (unchanged) runs the exact check on its dump. `ssm/xi_bounds.py` and `ssm/sym_check.py` (unchanged) give and check the per-node bounds.
- `code/independent/zd/`: the second program chain, written separately: `zd_check/` (automaton `zdaut.c`, exact certificate `cert.c`, per-node bounds `psi_bounds.py` and `psi_direct.py`, brute force `brute.c`, context tests `test_ctx.c`, `test_sym.c`, driver `runcheck.sh`), and a third Z^3 automaton program by a referee (`referee12_recency.cpp`, `recency_check.py`, `recency_xcheck.py`).
- `logs/zd/z3-recency/`: Z^3 build, certificate (`k18/wcert-15_16-k18B.log`), control (`k18/wcert-939_1000-k18B.log`), per-node bounds (`k18/xi-*.log`), the rank search (`search/`, heuristic, plays no role in the proof) and the referee's rerun (`referee12/`, including the depth-24 fingerprint comparison `cmp18.log`).
- `logs/zd/z4-z6-recency/`: Z^4 to Z^6 certificates (`wcert-*`), per-node bounds and family checks (`xi-*`, `fam-*`, `psiP-*`), rank search scripts and outputs.
- `logs/zd/independent-zd_check/`: the second chain's logs (prefix `C-` for the certificates of version 2; `A-` and `B-` are earlier rules that no stated bound uses) and a referee's random-walk test (`referee13-randwalk.c`, built against `../zdcommon.h` from `code/independent/zd/zd_check/`).
- `records/zd/`: the results records for Z^3 and Z^4 to Z^6, the independent check, the two referee reports, and the notes on the rule (`kill-rule-zd.md`).

Reproduce Z^6 (about one minute on 4 cores):
```
gcc -O2 -fopenmp -o pt_kill3d code/production/pt_kill3d.c -lm
gcc -O2 -fopenmp -o w_check   code/production/w_check.c   -lm
KILLRD="19 0 10 9 1 2 8 3 4 5 6 7  19 0 10 8 9 1 7 2 3 4 5 6 0" DUMP=z6.bin ./pt_kill3d zd 6 14
WCERT="$(cat logs/zd/z4-z6-recency/Pz6-3025.txt)" ./w_check z6.bin
```
Z^5 is the same with `zd 5 14` and its rank string; Z^4 (`zd 4 16`) and Z^3 (`zd 3 18`) need about 10 to 15 GB of memory.

## Contents

- `paper/`: the paper (`paper.pdf`, 15 pages, version 2) and its LaTeX source (`paper.tex`, amsart; compiles with pdflatex).
- `code/production/`: the programs that produced the certificates (C with OpenMP, and Python with mpmath).
  - `pt_kill_w.c` (Z²) and `pt_lattice_w.c` (honeycomb, triangular) build the covering automaton of the pruned tree.
  - `w_check.c` runs the exact weighted check on a dumped automaton (`pt_kill_w.c` checks in-process).
  - `ssm/xi_bounds.py` bounds ξ_q(d) rigorously.
  - `ssm/sym_check.py` proves sup Ψ ≤ P_d/2^40 for the per-node factors by interval branch and bound.
- `code/independent/`: a second, separately written implementation, which never read the production code.
  - `autom_w.c` (Z²), `planar_w.c` and `planar_free.c` (honeycomb, triangular) build the automata and run the check.
  - `psi_bb.c`, `xi_exact.py` and `psi_j_iv.py` give the per-node bounds.
  - `brute.c` counts free walks by brute force.
  - `ref3/node_iv.py` is a referee's own rigorous per-node bounds for the triangular K = 18 certificate (`negtest.py` checks that it fails just below the true values).
  - `ref4/` to `ref11/` hold the referees' own code for the eight Archimedean certificates (lattice geometry from Euclidean coordinates, brute-force free walks, their own suffix automata, and per-node bounds on the full cube [0,1]^d): kagome (4), 4.8² (5), 3.12² (6), 3.4.6.4 (7), 4.6.12 (8), 3⁴.6 (9), 3³.4² (10), 3².4.3.4 (11). The referees used `arch/arch_free.c` unchanged as their certificate checker.
  - `arch/` holds a third program, `arch_free.c`, that reads a `.lat` file and takes one root per vertex class, so on the honeycomb lattice it covers both sublattices at once. It comes with `psi_arch.py` and with `rotcheck.py`, which checks the planar orientation of the lattice file.
- `lattices/`: the lattice files `honeycomb.lat` and `tri.lat`, and for the Archimedean certificates `kagome36.lat`, `4-8-8.lat`, `3-12-12.lat`, `3-4-6-4.lat`, `4-6-12.lat`, `3-3-3-3-6.lat` (3⁴.6, one hand), `3-3-3-4-4.lat` (3³.4²) and `3-3-4-3-4.lat` (3².4.3.4). Each file gives a period N, the vertex classes, and for each class its integer neighbour vectors; the rotation is the counter-clockwise order of these vectors.
- `logs/production/`: a fresh rerun of the production programs from this archive (2026-12-04; cloud VM, 4 cores, 15 GB, gcc 13.3; each run takes minutes, the slowest being the triangular `sym_check` at about 15 min). All runs PASS. The triangular K = 18 files (`cert_triangular_K18`, `sym_check_triangular`, `xi_bounds_triangular_K18`, plus the float `scan`, `wopt` and unweighted `growth` runs) were made the same evening with the same code; `earlier-k16/` holds the K = 16 certificate for λ = 1.443 of an earlier version.
- `logs/independent/`: logs of the independent check (2026-12-04, same kind of machine). `wcert_*` are the certificates with the checker's own P values, `paperP_*` the certificates with the paper's P values, `ctrl_*` the controls just above each λ (all fail, as they should), and `psi_*`, `xi_z2` the per-node bounds. `harness*` and `unw_z2` replay the automata against brute-force walk counts, and `rotcheck` checks the orientation. `tri18/` holds the triangular K = 18 checks: the second program with its own bounds (`psi_tri18`, `wcert_tri18_*`) and a referee's rerun (`j1`–`j9`: per-node bounds with its own code `code/independent/ref3/node_iv.py`, certificates with `planar_w` and `arch_free` under both sets of P values, the control at λ = 1.452, which fails, and float checks). `earlier-k16/` holds the K = 16 triangular checks of an earlier version.
- `logs/archimedean/<lattice>/`: the logs of the eight Archimedean certificates (2026-12-05, cloud VM, 4 cores, 15 GB, gcc 13.3), production and second program together: `build*` (automaton build), `cert*` (exact check with `w_check`, root rows included), `ctrl*` (the control just above λ, which fails), `xi_bounds*`, `sym_check*`, `scan*` (float q-scans), `indep*_paperP` and `indep*_ownP` (`arch_free wcert` with the table's P and with `psi_arch.py`'s own P), `indep*_replay` (automaton against brute-force free walks), `psi_arch*`. In `33434-k19/` (3².4.3.4) the exact checks with `w_check` are `wcheck*` and the float q-scans `lam*`.
- `records/archimedean/`: for each Archimedean lattice the results record (`<lattice>-k<K>-2026-12-05.md`) and the report of a fresh AI referee (`referee4` to `referee11`), each of which accepted the certificate.
- `records/`: the verification records. `final-verification` is the independent end-to-end check (for the triangular lattice it covers the earlier K = 16 certificate), `referee2-final` is an AI referee report on the draft, and `referee3-tri145` and `tri-k18` cover the triangular K = 18 certificate. The other four are the build and check notes of the weighted criterion.
- `MANIFEST.sha256`: hashes of every file.

Local scratch and archive paths in the logs are shortened to `<scratch>/` and `<archive>/`. The records quote paths of the private lab repository: `src/` there is `code/production/` here, `src/indep/` is `code/independent/`, `../saw/src/lattices/` and `problems/saw/src/lattices/` are `lattices/`, `results/<lattice>-…-logs/` is `logs/archimedean/<lattice>/`, and the referee scripts `notes/refereeN-*` are in `code/independent/refN/`; files they mention that are not listed above (other notes and results) are not part of this archive.

## Reproduce (production)

```
gcc -O2 -fopenmp -o pt_kill_w    code/production/pt_kill_w.c    -lm
gcc -O2 -fopenmp -o pt_lattice_w code/production/pt_lattice_w.c -lm
gcc -O2 -fopenmp -o w_check      code/production/w_check.c      -lm

# per-node factors (mpmath)
python3 code/production/ssm/xi_bounds.py 51/20 8059/5000 4
python3 code/production/ssm/sym_check.py 51/20 8059/5000 452308086358/1099511627776 452366100622/1099511627776
python3 code/production/ssm/sym_check.py 1031/200 14201/10000 599329303310/1099511627776
python3 code/production/ssm/sym_check.py 29/20 69/40 328736044292/1099511627776 335346695402/1099511627776 335704208807/1099511627776 335704208807/1099511627776

# Z², k = 26 (about 6 min, about 5 GB)
KILL_RANK=201 WCERT="424009119343 452308086358 452366100622 452366100622" ./pt_kill_w zd 2 26

# honeycomb, K = 30
KILL_RANK=01 DUMP=hc30.bin ./pt_lattice_w lattices/honeycomb.lat 30
WCERT="599317316963 599329303310 599329303310" ./w_check hc30.bin

# triangular, K = 18 (about 3 min and 5-6 GB to build)
KILL_RANK=03421 DUMP=tri18.bin ./pt_lattice_w tri 18
WCERT="298285227361 328736044292 335346695402 335704208807 335704208807 335704208807" ./w_check tri18.bin
```

Each certificate run ends with `exact check ... PASS` and the largest ratio (A M x)_s / x_s found: 0.999751090877 (Z²), 0.999941638464 (honeycomb), 0.999660392949 (triangular) in `logs/production/`. The production Z² automaton stores the root's four children, which are equivalent under rotation, as one transition of multiplicity 4, so it reports 3 fewer transitions (188,496,306) than the independent program (188,496,309); the state counts agree and both pass.

## Reproduce (independent)

```
gcc -O2 -fopenmp -o autom_w   code/independent/autom_w.c   -lm
gcc -O2 -fopenmp -o planar_w  code/independent/planar_w.c  -lm
gcc -O2 -fopenmp -o arch_free code/independent/arch/arch_free.c -lm
gcc -O2          -o psi_bb    code/independent/psi_bb.c    -lm

./autom_w 26 424009119343 452308086358 452366100622
./planar_w wcert hc 30 1031 200 14201 10000 599317316963 599329303310
./planar_w wcert tri 18 29 20 69 40 298285227361 328736044292 335346695402 335704208807 335704208807
./arch_free wcert lattices/honeycomb.lat 01 30 599317316963 599329303310
./arch_free wcert lattices/tri.lat 03421 18 298285227361 328736044292 335346695402 335704208807 335704208807

./psi_bb 3 51 20 452366100622        # q = 8059/5000 is fixed in psi_bb.c
python3 code/independent/arch/psi_arch.py 1031 200 14201 10000 2 1e-5
python3 code/independent/arch/psi_arch.py 29 20 69 40 5 1e-5
python3 code/independent/ref3/node_iv.py   # see its docstring; the referee's own per-node bounds
```

`records/final-verification-2026-12-04.md` lists every run, with times, state counts and results.

## Reproduce (Archimedean lattices)

The same programs, built as above. Each build takes 1–4 min and up to 8 GB; each `arch_free wcert` 2–10 min. The P values are those of the table; for `sym_check.py` divide by 2^40 = 1099511627776.

```
# kagome, K = 24, lambda = 78/25, q = 8/5
python3 code/production/ssm/xi_bounds.py 78/25 8/5 4
python3 code/production/ssm/sym_check.py 78/25 8/5 495685573664/1099511627776 495937387911/1099511627776 495937387911/1099511627776
KILL_RANK=021 DUMP=kag24.bin ./pt_lattice_w lattices/kagome36.lat 24
WCERT="463731042915 495685573664 495937387911 495937387911" ./w_check kag24.bin
./arch_free wcert lattices/kagome36.lat 021 24 463731042915 495685573664 495937387911
./arch_free autom lattices/kagome36.lat 021 24 20
python3 code/independent/arch/psi_arch.py 78 25 8 5 4

# 4.8^2, K = 32, lambda = 117/20, q = 141/100
python3 code/production/ssm/xi_bounds.py 117/20 141/100 3
python3 code/production/ssm/sym_check.py 117/20 141/100 623409339589/1099511627776 623409339589/1099511627776
KILL_RANK=01 DUMP=488.bin ./pt_lattice_w lattices/4-8-8.lat 32
WCERT="623348528284 623409339589 623409339589" ./w_check 488.bin
./arch_free wcert lattices/4-8-8.lat 01 32 623348528284 623409339589
python3 code/independent/arch/psi_arch.py 117 20 141 100 3

# 3.12^2, K = 40, lambda = 37/4, q = 1373/1000
python3 code/production/ssm/xi_bounds.py 37/4 1373/1000 3
python3 code/production/ssm/sym_check.py 37/4 1373/1000 705761756151/1099511627776 705761756151/1099511627776
KILL_RANK=01 DUMP=31212.bin ./pt_lattice_w lattices/3-12-12.lat 40
WCERT="705526185078 705761756151 705761756151" ./w_check 31212.bin
./arch_free wcert lattices/3-12-12.lat 01 40 705526185078 705761756151
python3 code/independent/arch/psi_arch.py 37 4 1373 1000 3

# 3.4.6.4, K = 24, lambda = 371/125, q = 8/5
python3 code/production/ssm/xi_bounds.py 371/125 8/5 4
python3 code/production/ssm/sym_check.py 371/125 8/5 484979343565/1099511627776 484979343565/1099511627776 484979343565/1099511627776
KILL_RANK=021 DUMP=3464.bin ./pt_lattice_w lattices/3-4-6-4.lat 24
WCERT="454607047268 484979343565 484979343565 484979343565" ./w_check 3464.bin
./arch_free wcert lattices/3-4-6-4.lat 021 24 454607047268 484979343565 484979343565
python3 code/independent/arch/psi_arch.py 371 125 8 5 3

# 4.6.12, K = 32, lambda = 613/100, q = 703/500
python3 code/production/ssm/xi_bounds.py 613/100 703/500 3
python3 code/production/ssm/sym_check.py 613/100 703/500 632167603847/1099511627776 632167603847/1099511627776
KILL_RANK=01 DUMP=4612.bin ./pt_lattice_w lattices/4-6-12.lat 32
WCERT="632164070081 632167603847 632167603847" ./w_check 4612.bin
./arch_free wcert lattices/4-6-12.lat 01 32 632164070081 632167603847
python3 code/independent/arch/psi_arch.py 613 100 703 500 3

# 3^4.6, K = 19, lambda = 2, q = 131/80
python3 code/production/ssm/xi_bounds.py 2/1 131/80 5
python3 code/production/ssm/sym_check.py 2/1 131/80 400211936796/1099511627776 401331819538/1099511627776 401331819538/1099511627776 401331819538/1099511627776
KILL_RANK=1230 DUMP=33336.bin ./pt_lattice_w lattices/3-3-3-3-6.lat 19
WCERT="374039791511 400211936796 401331819538 401331819538 401331819538" ./w_check 33336.bin
./arch_free wcert lattices/3-3-3-3-6.lat 1230 19 374039791511 400211936796 401331819538 401331819538
python3 code/independent/arch/psi_arch.py 2 1 131 80 5

# 3^3.4^2, K = 20, lambda = 47/25, q = 17/10
python3 code/production/ssm/xi_bounds.py 47/25 17/10 5
python3 code/production/ssm/sym_check.py 47/25 17/10 382596613214/1099511627776 389324762976/1099511627776 389324762976/1099511627776 389324762976/1099511627776
KILL_RANK=0321 DUMP=33344.bin ./pt_lattice_w lattices/3-3-3-4-4.lat 20
WCERT="348113623849 382596613214 389324762976 389324762976 389324762976" ./w_check 33344.bin
./arch_free wcert lattices/3-3-3-4-4.lat 0321 20 348113623849 382596613214 389324762976 389324762976
python3 code/independent/arch/psi_arch.py 47 25 17 10 5

# 3^2.4.3.4, K = 19, lambda = 3737/2000, q = 17/10
python3 code/production/ssm/xi_bounds.py 3737/2000 17/10 5
python3 code/production/ssm/sym_check.py 3737/2000 17/10 381338745811/1099511627776 388008978809/1099511627776 388008978809/1099511627776 388008978809/1099511627776
KILL_RANK=0321 DUMP=33434.bin ./pt_lattice_w lattices/3-3-4-3-4.lat 19
WCERT="347044366675 381338745811 388008978809 388008978809 388008978809" ./w_check 33434.bin
./arch_free wcert lattices/3-3-4-3-4.lat 0321 19 347044366675 381338745811 388008978809 388008978809
python3 code/independent/arch/psi_arch.py 3737 2000 17 10 5
```

The largest ratios found are in `logs/archimedean/*/cert*` (for 3².4.3.4, `wcheck33434_18685.txt`) and match the table. Each `records/archimedean/<lattice>-…md` lists the steps with their results, and the referee report beside it lists the referee's own runs.

## AI use

This work was done jointly by the author and AI agents (Anthropic's Claude). All checks described here were made by AI systems. Each Archimedean certificate was produced by two programs and then reviewed by a separate AI referee with its own code. No human referee or outside expert has checked the work yet.

## Licence

Code in `code/`: MIT licence (`LICENSE-MIT`). The paper (`paper/`), logs (`logs/`), records (`records/`) and lattice files (`lattices/`): Creative Commons Attribution 4.0 International (CC BY 4.0, `LICENSE-CC-BY-4.0`).

Contact: one@12code4.com
