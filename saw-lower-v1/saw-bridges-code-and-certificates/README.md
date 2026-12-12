# Certified lower bounds for SAW connective constants from irreducible bridges: code and certificates

Companion archive to the preprint "Irreducible bridges evaluated at a point: certified lower
bounds for self-avoiding-walk connective constants on the square, triangular, kagome and five
other Archimedean lattices" by Juan Hernandez (Independent
researcher; 12code4), 2026. Contact: one@12code4.com. DOI of this record: 10.5281/zenodo.24625408.

## Layout
- `certificates/`: the nine headline certificates.
  - `bridges_cert_L17.txt`, `bridges_cert_L18_beam.txt`: square lattice, mu(Z^2) >= 2.628119413.
  - `bridges_tri_cert_L14_beam.txt`: triangular lattice, mu >= 4.124341087.
  - `periodic/`: kagome (W21) and the Archimedean lattices 3^4.6 (W17), 3^3.4^2 (W15),
    3^2.4.3.4 (W20), 3.4.6.4 (W28), 4.6.12 (W35).
- `check/`: exact checkers, Python 3 standard library only (`fractions`).
- `code/`: the C generators of the bridge enclosures, lattice specifications and run scripts.
- `logs/`: run logs and checker outputs for the certificates.

## Checking (no compilation needed)
    python3 check/check_z2_cert.py certificates/bridges_cert_L17.txt certificates/bridges_cert_L18_beam.txt
    python3 check/check_z2_cert.py --tri certificates/bridges_tri_cert_L14_beam.txt
    python3 check/cert_fable.py certificates/periodic/*.txt      # minutes on one core
    python3 check/cert_centered.py certificates/periodic/*.txt   # centered (resolvent) form

`bridges_post.py`, `bridges_tri_post.py` and `bridges_per_post.py` are the post-checkers used in
production (run them from inside `check/`, since `bridges_tri_post.py` imports `bridges_post.py`).

## Regenerating
    gcc -O2 -fopenmp -frounding-math -o bper code/bridges_per.c -lm
(likewise `bridges_tm.c`, `bridges_beam.c`, `bridges_tri.c`). The first line of each log repeats
the command that produced it. The large runs need several GB of memory and hours of CPU time
(see the preprint, Section 5). The scripts in `code/scripts/` were written for the lab's
repository layout and may need paths adjusted.

## Licences
Code (`code/`, `check/`): MIT, see `LICENSE-MIT`. Certificates and logs: CC BY 4.0, see
`LICENSE-CC-BY-4.0`.

## How this was made
The code, proofs and checks were written and run by AI systems working with the author:
Anthropic's Claude wrote the code, proofs and text and refereed them; Google's Gemini (Jules)
ran the second, byte-identical Z^2 span-17 computation (logs/bridges_L17_jules.txt). No human
has refereed this work yet, the author included. See the preprint's AI statement.

`MANIFEST.sha256` lists a SHA-256 for every file.
