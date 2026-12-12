# Reproducing the bounds of "Self-avoiding walks: certified bounds" (SAW v2)

Juan Hernandez (Independent researcher with 12code4). Code: MIT licence (`LICENSE-MIT`).
Certificates, logs and data: CC BY 4.0 (`LICENSE-paper`).

Everything below runs on Linux with gcc ≥ 11 (OpenMP) and Python ≥ 3.10.
Python packages: `pip install -r requirements.txt` (mpmath, python-flint; numpy for a few
helper scripts). Paths are relative to the root of this archive.

The file `JOURNAL.md` is the full lab log (entries are tagged [proved], [verified], [sketch],
[heuristic], [literature]); `STATUS.md` is a summary. `notes/` holds the internal referee
reports. Some notes and logs name the machines and paths used at the time; they are kept
as they were written.

## 0. Files of the record

| file | what |
|---|---|
| `saw-v2.pdf` | the paper |
| `saw-v2-archive.zip` | this archive: source of the paper, all programs, two-dimensional certificates, logs, notes |
| `saw-v2-theoremH-d3.zip`, `saw-v2-theoremH-d4-d6.zip` | full certificates of Table 7 (Theorem 16): d = 3 (k = 11); d = 4, 5 (k = 9), 6 (k = 8) |
| (separate record) `z3k18*`, `trik18*`, `z4k16*` | certificate vectors of the largest upper bounds (about 4.3 GB), deposited separately, see §2.3 |

Every file has its SHA-256 hash in `SHA256SUMS` (archive contents and the two Theorem 16 zips) or in `LARGE-FILES.md`.

## 1. Lower bounds in two dimensions (section "Two-dimensional lower bounds and their certificates")

Exact checks of the stored certificates. Seconds to minutes, standard library only for
the first two lines.

```
python3 src/check_z2_cert.py results/bridges_cert_L17.txt results/bridges_cert_L18_beam.txt
python3 src/check_z2_cert.py --tri results/bridges_tri_cert_L14_beam.txt
```

Expected: `HOLDS: mu >= 2.627420369`, `mu >= 2.628119413`, `mu >= 4.124341087`.

Kagome and the five periodic Archimedean lattices (Theorem 15):

```
python3 src/referee_arch_lower_fable/cert_fable.py \
    results/kagome_beam/kagome_W21L_s1439e-7_cert.txt \
    results/arch_m3/3-3-3-3-6_W17_p2_cert.txt results/arch_m3/3-3-3-4-4_W15_p2_cert.txt \
    results/arch_m3/3-3-4-3-4_W20_p2_cert.txt results/arch_m3/3-4-6-4_W28_p2_cert.txt \
    results/arch_m3/4-6-12_W35_p2_cert.txt
python3 src/round2_claude/cert_centered.py <same files>
```

The stored outputs are next to each certificate (`*_check_fable.txt`,
`*_check_centered.txt`, `*_check_post.txt`). Expected lower bounds: 2.550092478,
3.268820050, 3.333102329, 3.352891509, 2.553025241, 1.783538885.

Regenerating the bridge data: compile with `gcc -O2 -fopenmp -frounding-math` the programs
`src/bridges_tm.c`, `src/bridges_beam.c`, `src/bridges_tri.c`, `src/bridges_per.c`; the
run scripts are `src/ci_*.sh`, `src/arch_m3/*.sh`, `src/kagome_beam/*.sh`, and the lattice
specifications are in `src/lattices/`. Run times and machines are in the logs in
`results/` and in the JOURNAL entries cited in `STATUS.md`.

## 2. Upper bounds for fixed lattices (tables "Exact certificates" and "Main results")

### 2.1 Z^d and the triangular lattice

```
gcc -O2 -fopenmp -o pt_auto src/pt_auto.c
gcc -O2 -fopenmp -o auto_lean src/indep_k18/auto_lean.c -lm
./auto_lean zd 5 14 3 5831227420630/658814640981      # mu(Z^5) <= 8.8510896054
./auto_lean zd 6 14 3 7062994098347/648963627511      # mu(Z^6) <= 10.8834976245
./auto_lean zd 8 12 3 10881448605114/729275959158     # Z^7..Z^12 likewise, Table 3
```

`auto_lean` builds the automaton with policy 3, computes its own Collatz–Wielandt vector
and checks each fraction given on the command line exactly ((Mx)_s·q ≤ p·x_s on every
reachable state). Our runs of Z^3 and 3^6 at k = 18 (about 230 M states) and Z^4 at
k = 16 (149 M states) each took 2 to 3 hours on a 4-core, 15 GB cloud machine
(`results/v2-checks-2026-12-06/upper/`, `z3k18.txt`, `trik18.txt`, and the Z^4 log in
`LARGE-FILES.md`). Smaller memories run in seconds to minutes.

### 2.2 Archimedean lattices

```
gcc -O2 -fopenmp -o pt_lattice src/pt_lattice.c -lm
./pt_lattice src/lattices/3-3-3-3-6.lat 17     # 3^4.6;  likewise 3-3-3-4-4 (17), 3-3-4-3-4 (16),
                                               # 3-4-6-4 (21), 4-8-8 (32)
```

4.6.12 uses the Cayley-graph automaton (subsection "The lattice 4.6.12 as a Cayley graph"):

```
gcc -O2 -fopenmp -o cpt src/coxeter/coxeter_pt.c -lm
gcc -O2 -fopenmp -o cv  src/coxeter/cox_verify.c -lm
XOUT=x36.bin ./cpt G2 36                         # about 23 min, 4.5 GB; prints 6047184772/3353014458
./cv G2 36 5 6047184772/3353014458 x36.bin       # second implementation, exact check: CERTIFIED
```

The logs of our runs are `results/coxeter/G2_k*_dmax5.txt`; the second-program checks at
k = 34 and k = 36 are in `results/coxeter/verify_k34/` and `verify_k36/`, with the hashes of
the vectors that were checked. `coxeter_pt` is deterministic, so the vector it writes has
the hash recorded there.

### 2.3 The stored vectors (Z^3 and 3^6 at k = 18, Z^4 at k = 16)

The vectors x and the policy bits of these three certificates are deposited separately from
this record (`LARGE-FILES.md` lists them with sizes and hashes). Join and decompress:

```
cat z3k18_x.bin.gz.part0? | gunzip > z3k18_x.bin       # sha256 96edd875...
cat trik18_x.bin.gz.part0? | gunzip > trik18_x.bin     # sha256 e5e688a7...
gunzip -k z3k18_choice.bin.gz trik18_choice.bin.gz
cat z4k16_x.bin.part0? > z4k16_x.bin                    # sha256 840767fe...
```

Check Z^4 at k = 16 with the streaming verifier, which shares no code with the producer
and does not use the producer's policy (our run: 17 minutes, 3.7 GB peak, 4 cores;
`results/verify_z4_k16/run_k16.log`):

```
gcc -O2 -fopenmp -o stream_verify src/verify_z4/stream_verify.c
./stream_verify 4 16 539725495624/79395317564 z4k16_x.bin.part00,z4k16_x.bin.part01,z4k16_x.bin.part02 z4k16_choice.bin
```

Z^3 and 3^6 at k = 18 were computed by `src/pt_auto.c` and, with identical fractions, by
`auto_lean`; the stored vectors are those of the `auto_lean` runs
(`XOUT=... CHOICEOUT=... ./auto_lean zd 3 18 3 47227186354/9998539367`, and `tri 18` with
6760995068/1603306391; logs `z3k18.txt`, `trik18.txt`).

## 3. Upper bound in every dimension (section "The upper bound in every dimension")

```
python3 src/hd_uniform_fast.py --k 12 --delta 3000    # the uniform certificate, d >= 32
python3 src/hd_uniform_cert.py --k 8 --J 4 --delta 1  # small test of the same construction
```

Output of the production run: `results/hd_uniform_k12_delta3000_cloud.txt`. The second
derivation is in `src/referee_thmD/`.

## 4. Lower bounds on Z^3 ... Z^6 (Theorem 16, Table 7)

Producer: `src/z3_certify.py` (python-flint ball arithmetic); the stored certificates are in
`saw-v2-theoremH-d3.zip` and `saw-v2-theoremH-d4-d6.zip` (format: docstring of `_store_certificate`; each zip has its own `SHA256SUMS`). Checks, in
a separate directory after unzipping:

```
python3 results/v2-checks-2026-12-06/checker/a1_cw_check.py d6_window_k8_p75 10.877124711
python3 results/v2-checks-2026-12-06/checker/a2_automaton.py d6_window_k8_p75
```

`a1_cw_check.py` checks the Collatz–Wielandt inequality exactly on every state and that the
claim fails when raised by 1e-9; `a2_automaton.py` rebuilds the automaton. The d = 6 check
takes under a minute; d = 3 (1.1 M states, 5.3 M weights) takes much longer. The weight recomputations are in
`results/push-2026-12-07/referee/` (`cert_weights.py`, `cert_weights_ld.py`).

## 5. Lower bound in every dimension (section "The lower bound in every dimension")

```
python3 src/hd_lower_uniform.py --dmin 7 --dmax 199 --N 16     # per-d constants C(d)
python3 src/hd_lower_uniform.py --dmin 7 --dmax 8 --N 18       # d = 7, 8 with N = 18
python3 src/hd_lower_uniform.py --uniform --D1 200 --C 19      # d >= 200
```

Outputs: `results/hd_lower_perd_N16_d7-199.txt`, `results/hd_lower_perd_N18_d7-8.txt`,
`results/hd_lower_uniform_N16.txt`. The referee's code is in `src/referee_thmL_fable/` and
`src/referee_hd_lower/`.

## 6. Tests

```
python3 -m pytest tests/
```
