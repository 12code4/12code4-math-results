# Partial re-decide of the Entry 169 cheap K lines (machine 2)

Checker: src/refg7m_exact_m2_claude.c (independent exact checker), driver src/refg7m_redecide_m2_claude.py,
seed 99 shuffle, node cap 3e7, one persistent checker per shard, 1 core each, 2 shards. Cloud VM (4 cores, 15 GB).

Stopped by the agreed stop rule (projected total > 8 core-hours) on 2026-11-27.

| certificate | selected | decided | OK | FAIL | CAP | CPU s | mean s/line | projected full |
|---|---|---|---|---|---|---|---|---|
| prod0 | 17,449 | 3,000 | 3,000 | 0 | 0 | ~3,300 | 1.11 | ~5.4 h |
| prod1 | 10,982 | 611 | 611 | 0 | 0 | ~2,790 | 4.57 (one line 2,172 s) | ~13.9 h |
| cmpB | 2,408 | 443 | 443 | 0 | 0 | ~146 | 0.33 | ~0.2 h |

[verified] every decided line is OK (4,054 lines, random sample by fixed shuffle). This is a sample,
not a full re-decide: it does not verify Entry 169.
`--summary` on each prefix reproduces the counts.
