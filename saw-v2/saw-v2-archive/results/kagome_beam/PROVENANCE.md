# Provenance of results/kagome_beam/ (Claude, 2026-11-26)

Machine: cloud container, 4 cores (Intel Xeon 2.3 GHz), 15 GB; this lane used 1 core (`taskset -c 2`) and `ulimit -v 5000000`.
Compiler: gcc 13.3.0 (Ubuntu 13.3.0-6ubuntu2~24.04.1); Python 3 with fractions only.

| binary | source | build | used for |
|---|---|---|---|
| bper_base | `src/bridges_per.c` at 647615b/dccfd29 (sha256 4fd973b0dde034cf...) | `gcc -O2 -fopenmp -frounding-math -o bper bridges_per.c -lm` | `off_*_base.txt` |
| bper (beam) | `src/bridges_per.c` at c86b3b2 (sha256 e3954597ab227c68...) | same | `beamval_*`, `beamcert_*`, `off_*_new.txt` |
| bper_v3 (beam + lean) | `src/bridges_per.c` at 0d6e840 (sha256 0df2b23826607293...; binary sha256 e534a91452ab1dc7...) | same | `leanval_*`, `leancert_*`, `kagome_W21L_*` |

Commands: `src/kagome_beam/run_validation.sh`, `run_lean_validation.sh`, `run_kagome_w21_lean.sh` (each output file's first line repeats its command).
Merging: `src/round2_claude/merge_certs.py`. Checks: `src/kagome_beam/beamval_check.py` (beam/lean <= certified upper end, exact),
`src/round2_claude/cert_centered.py`, `src/referee_arch_lower_fable/cert_fable.py`, `src/bridges_per_post.py` (all unchanged).

Headline: `kagome_W21L_s1439e-7_cert.txt` (x = 0x1.918dd72e66079p-2), checks in `kagome_W21L_s1439e-7_check_{centered,fable,post}.txt`.
Probe at Entry 28's x: `kagome_W21L_probe_cert.txt` (classes 0, 1 from `results/round2_claude/kagome_W21p_s1140e-7_start{0,1}.txt`,
class 0 re-run byte-identical in `kagome_W21L_probe_start0.txt`).
