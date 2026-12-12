Referee R35 (machine 2): independent per-M coverage check of Theorem F3 (Entry 169) at its 18 claimed M.
Note: problems/erdos-708/notes/r35_f3cover_m2_claude.md.  Code: src/refg7m_f3cover_m2_claude.py (driver + line audit),
src/refg7m_f3cover_m2_claude.c (frontier maxima + hint-free certificate search), src/refg7m_f3cover_test_m2_claude.py (unit test),
commit 21852c2; stage 1 reused from R29 (refg7m_pool/enum, refereed in Entry 166).
Rerun (from src/, W a scratch dir): gcc -O2 -o W/refg7m_enum_m2_claude refg7m_enum_m2_claude.c; gcc -O2 -o W/refg7m_f3cover_m2_claude refg7m_f3cover_m2_claude.c;
  python3 refg7m_f3cover_m2_claude.py W 99 100 102 104 105 106 108 110 111 112 114 115 116 117 118 120 122 124   (~5 min, 1 core, < 0.5 GB)
f3cover_99_124.txt     main result (claimed M)
open_119_121_123.txt   informational, open M
controls.txt           unit test, negative controls, M0 = 119 dependence, K-reference census, corruption test of the audit

R35b (2026-11-27, machine 2): extension to all 21 composite M in [99, 124] (adds 119, 121, 123, closed by Entry 172) with the K lines of
close119/{parta,partb,partc} added (8 files). Code commits f94c503 (main run) and bd69db4 (control options). Addendum in the same note.
  python3 refg7m_f3cover_m2_claude.py W 99 100 102 104 105 106 108 110 111 112 114 115 116 117 118 119 120 121 122 123 124   (~6 min, 1 core, < 0.4 GB)
f3cover_99_124_all21.txt   main result, all 21 M (862,650 maxima, 0 uncovered, 0 invalid)
controls_r35b.txt          controls: the 4 undecided K lines removed, R35 files only, F2 only, chunk dependence, ref-list only
