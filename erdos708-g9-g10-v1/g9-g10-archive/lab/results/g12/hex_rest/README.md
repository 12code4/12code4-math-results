# GX(12,16,18) second checker, remainder after 2026-12-14 03:40 UTC

`hexact dec 18` (src/refg8_hexact_m2_claude.c, `gcc -O2`) had finished, in input order and all OK,
the first 21,803 sets of `../anti_n12_r16_p0.txt` and the first 19,334 of `../anti_n12_r16_p1.txt`
(outputs `../hex_n12_T18_p{0,1}.txt`; both processes were stopped at that point).
The rest: `rest_p0.txt` = lines 21,804–35,771 of anti_n12_r16_p0.txt (13,968 sets),
`rest_p1.txt` = lines 19,335–35,772 of anti_n12_r16_p1.txt (16,438 sets), each dealt round-robin
into four chunks with `split -n r/4 -d` (A_00..A_03 from p0, B_00..B_03 from p1).
Run: `./hexact dec 18 < A_0K > hex_A_0K.txt` (and B), one process per chunk.

## Second check of the remainder by hbox (2026-12-14)
Sessions A and B ran hexact on the chunks from 03:30 UTC; sets with M = 330 and many multiples of 11 took
15–46+ min each there. The whole remainder was therefore checked here by `hbox 18 --auto`
(src/g9g11/hbox_check_claude.c at commit 16ddbc0, written independently of g7f_window2 and hexact,
refereed in results/g9-g11/referee-hbox/REPORT.txt): `hbox_rest_p0.txt` (13,968 sets) and
`hbox_rest_p1.txt` (16,438 sets), all OK, 0 FAIL, 0 ERROR, about 60 min wall (05:35–06:35 UTC) on two cores of the
shared 4-core cloud container. Every output line was matched to its input set (M and the full
factorisation of ∏A). With `../hex_n12_T18_p{0,1}.txt` (hexact, first 21,803 and 19,334 sets) every one
of the 71,543 representatives now has a second exact check. A and B's partial hexact outputs, if
pushed, add a third check on the sets they finished.
