# Second-code reruns of four Archimedean upper-bound headlines (2026-12-07, cloud)

Code: the ledger's independent programs `arch_c_lean.c` (sha256 9dcee93f6b6d9494…) and `arch_c.c`
(2c9e7d8f9ff66944…), taken unchanged from `ledger/checkers/saw-upper/` on branch
`claude/project-thread-petzhx`; built with `gcc -O2`. No lab code (`pt_lattice.c`) was used; only
the lattice files `src/lattices/*.lat` are shared. `arch_c` (128-bit keys) was used for 4.8² at
k = 32 because the lean key packing needs K·BITS ≤ 52.
Machine: cloud container, 4 cores / 15 GB, two lanes of one thread each, nice 10.

| lattice | k | dmax | states | transitions | certificate | same as lab? | wall, peak RSS |
|---|---|---|---|---|---|---|---|
| 3.4.6.4 | 21 | 5 | 106,037,466 | 231,485,868 | 7592328236/2918107634 | identical | 2547 s, 5.0 GB |
| 3².4.3.4 | 16 | 5 | 42,418,592 | 119,548,420 | 2383182818/693386006 | identical | 1007 s, 2.3 GB |
| 4.8² | 32 | 7 | 65,081,184 | 104,579,196 | 1189643569/651137086 | identical | 1766 s, 3.4 GB |
| 3³.4² | 17 | 5 | 56,222,852 | 156,436,050 | 5313547286/1558531729 | identical | 1495 s, 3.0 GB |

Each run certifies its own fraction exactly (128-bit) and also certifies the lab's claimed fraction
("violating rows 0 -> CERTIFIED"). Policy-iteration λ sequences match the lab logs to 12 digits;
switch counts differ slightly (different counting/tie rule, as in Entry 40). SCAP/TCAP were set
about 10% above the lab's counts (capacity only). Logs: `lane1.log`, `lane2.log`.
