# Reproducing the bound κ₃ ≤ 1.4374413

This archive accompanies the paper *A diagonal transfer-matrix upper bound for the hard-core
entropy of Z³* (Juan Hernandez, `paper/kappa3-upper.pdf`). It holds the programs, the two test
vectors, the run logs and the results. All commands are run from the archive root
(`kappa3-archive/`) on Linux with gcc (OpenMP) and Python 3. The certificate scripts use only
the Python standard library. NumPy is needed only for the small-case tests in `src/indep/` and
`src/exact/`.

## 0. Unpack and check

The archive is split into three zip files so that each stays under an upload size limit. Unzip
all three into the same folder:

```
unzip kappa3-archive-part1-main.zip
unzip kappa3-archive-part2-v58a.zip
unzip kappa3-archive-part3-v58b.zip
cd kappa3-archive
sha256sum -c MANIFEST.sha256
```

The (5,8) test vector is stored in three pieces. Rebuild and check it:

```
cat test-vectors/v58.bin.part00 test-vectors/v58.bin.part01 test-vectors/v58.bin.part02 > test-vectors/v58.bin
(cd test-vectors && sha256sum -c v58.bin.sha256)
```

Expected: `v58.bin: OK`, SHA-256
`f35fb87f75327570f4fb7db3b867f592d6e35c916eb8867a82f2ba9d9f6801af` (float32 little-endian,
229,345,007 entries, 917,380,028 bytes). The (6,6) vector `test-vectors/v66.bin` has SHA-256
`ce319d05be92c2ce49432bc51f515f7e36b00dd55ffed1236ecc3b12171abbed`.

## 1. Certificate 1: `src/diagtube.c`

Build:

```
cd src
gcc -O2 -fopenmp -frounding-math -o diagtube diagtube.c -lm
```

Run the Collatz–Wielandt certificate on the stored vector (0 power iterations, then one pass of
M Mᵀ with every addition rounded upward in every thread):

```
./diagtube 5 8 0 -c ../test-vectors/v58.bin
```

Memory: about 10 GB (the program reports `buffers 4.29+5.82 GB`). Expected output
(`logs/cert58.log`):

```
a=5 B=8 N=40 states=229345007 (line states 47), buffers 4.29+5.82 GB
CERT a=5 B=8 N=40 lambda_upper=4047704436644.9263 argmax=48797423 vmin=0.000237869
kappa3_upper(approx, outward-rounded later)=1.437441270977
```

The runtime of this pass was not logged. It does the same work as one power-iteration step,
which took about 83 s on 4 cloud cores (`logs/run58.log`).

Exact outward-rounded root (integer arithmetic):

```
python3 root_up.py 4047704436644.9263 40 10
```

Expected:

```
kappa_3 <= 1.4374412710  (exact check: (14374412710/10^10)^80 >= L)
```

The (6,6) certificate is the same with `./diagtube 6 6 0 -c ../test-vectors/v66.bin`
(expected `lambda_upper=225401135016.26892`, 14 s on 4 cores), then
`python3 root_up.py 225401135016.26892 36 10`, expected `kappa_3 <= 1.4377386434`.

## 2. Certificate 2: independent program `src/indep/`

From the archive root:

```
bash src/indep/run_cert.sh 5 8 test-vectors/v58.bin 4
```

The script builds `src/indep/tubecheck` itself
(`gcc -O2 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off`), runs the certificate in
double precision with upward rounding and finishes with the exact root (`kappa_bound.py`).
Memory: about 3 GB (0.92 GB vector, 1.84 GB for Mᵀv in doubles, about 80 MB per thread).
Runtime: 270 s with 4 threads. Expected output (`results/indep-cert58-2026-12-04.log`; the
machine, date and commit lines will differ, and the commit prints `?` outside a git checkout):

```
vector: test-vectors/v58.bin  sha256 f35fb87f75327570f4fb7db3b867f592d6e35c916eb8867a82f2ba9d9f6801af
a=5 B=8 q=47 states=229345007 threads=4
CERT a=5 B=8 q=47 states=229345007
R_upper (>= max_s (M M^T v)_s / v_s >= lambda_max(M M^T)) = 4047698596213.9541  hex 0x1.d736d188bafa2p+41
R_UPPER_HEX 0x1.d736d188bafa2p+41
argmax state index 212215173
kappa3 <= R^(1/80) ~ 1.437441245051 (float display; use kappa_bound.py for a rigorous decimal)
kappa_3 <= 1.437441245052   (exact check: d^80 >= R = 4047698596213.954)
```

For (6,6): `bash src/indep/run_cert.sh 6 6 test-vectors/v66.bin 4`, expected
`R_UPPER_HEX 0x1.a3d77f454389ep+37` and `kappa_3 <= 1.437738617457` (19 s with 3 threads,
`results/indep-cert66-2026-12-04.log`).

## 3. Certificate 3: exact integer arithmetic, `src/exact-mod/`

A fourth program, written from the theorem statement alone, recomputes the certificate for the same
vector exactly (V = 2^36 v as integers, M Mᵀ V in unsigned 128-bit integers, only additions of
nonnegative numbers; every intermediate value is below 2^98, checked at start):

```
gcc -O2 -fopenmp -o src/exact-mod/ringcert src/exact-mod/ringcert.c -lm
OMP_NUM_THREADS=4 src/exact-mod/ringcert cert 5 8 test-vectors/v58.bin cand58.txt
python3 src/exact-mod/finish.py cand58.txt 80
```

Memory: about 8.2 GB; runtime about 290 s with 4 threads. Expected (results/final-check-2026-12-04.md,
results/final-check-run58-2026-12-04.log):
R = 104972211812705410165003 / 25933801472 = 4047698596213.93997…, R^(1/80) = 1.437441245051…,
and 1.4374412710^80 ≥ R. For (6,6) the same program reproduces
R = 1412601577155889005377 / 6267064320 (`python3 src/exact-mod/finish.py cand66.txt 72 14377386434`).

## 4. Further checks

- Exact-integer certificate for (6,6) (`src/exact/`): procedure and expected values in
  `results/exact-check-2026-12-04.md`.
- Small-case tests of the independent program against direct counts:
  `results/indep-check-2026-12-04.md`.
- Producing a new test vector by power iteration: `./diagtube 5 8 20 -s new58.bin` (float32;
  20 iterations of about 83 s on 4 cores, about 10 GB; the file is written every 10 iterations
  and after the last). The certificates above are for the stored vectors.

## 5. Paper

```
bash paper/build.sh
```

Needs `pdflatex` (Debian/Ubuntu: `texlive-latex-recommended texlive-latex-extra
texlive-fonts-recommended`). Writes `paper/kappa3-upper.pdf`; auxiliary files go to
`paper/build/`.

## Licenses

Code (`src/`, `paper/build.sh`): MIT, see `LICENSE-MIT`. Paper, results, notes, logs and test
vectors: CC BY 4.0, see `LICENSE-CC-BY-4.0.txt`.
