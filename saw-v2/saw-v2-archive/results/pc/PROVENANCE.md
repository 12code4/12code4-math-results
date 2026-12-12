# Provenance of the owner-PC runs (added 2026-10-15, per write-up §2 item 5)
- **Code:** `problems/saw-connective/src/pt_auto.c` at commit **c98c4cf**. The file is unchanged from c98c4cf to the commit of this note (`git log -- pt_auto.c`). The binary `tools/build/pt_auto.exe` was built 2026-10-15 13:23 (local), after c98c4cf.
- **Compiler:** WinLibs gcc 16.2 (MinGW-w64), via `bash lab/build_local.sh problems/saw-connective/src/pt_auto.c pt_auto` (`-O2 -static -fopenmp -frounding-math`).
- **Machine:** owner's PC, Ryzen 7 5800X3D (8 cores / 16 threads), 32 GB, Windows 11; 12 threads.
- **Commands**, from the PC job log, both launched through the PC-job wrapper:
  - `pt_auto_z3_k18_pc.txt`: `./tools/build/pt_auto.exe zd 3 18`, 2026-10-15 13:23:53–13:31:59 local, rc = 0.
  - `pt_auto_tri_k18_p3_pc.txt`: `./tools/build/pt_auto.exe tri 18`, policy 3 (the output header records `policy_alt 3`), 13:32:22–14:13:36 local, rc = 0.
- `pt_auto_z3_k18_p3_pc.txt` (2026-10-16): `PT_POLICY=3 OMP_NUM_THREADS=12`, `./tools/build/pt_auto.exe zd 3 18`, run through the PC-job wrapper, 09:11:22–09:43:16 local, rc = 0. Same binary (pt_auto.c at c98c4cf, gcc 16.2).
