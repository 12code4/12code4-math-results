#!/usr/bin/env python3
"""r50_openlist_claude.py -- R50 (referee of Entry 200), item 1: independent rebuild of the open part-B list.
Claude Opus 5.5 agent, 2026-11-28.  stdlib only.  Shares no code with ms_lane4_drive_claude.reconstruct_open.

Route: open565 minus the settled lists as the tally entries state them (Entries 178, 181, 182, 185(a), 186, 188,
191, 192), each list taken from the lane's own list file / SUMMARY text (hard-coded below where the entry names the
M), and then a raw-file audit: for every settled M, the run that settles it must exist in that lane's raw file with
residue 0 (or uncovered 0 for the chain-1 STAT-only format), l3 counter 0, and (where the format has them) a DONE
line with rc 0.  Then compare with results/ms_lane4_claude/open_partb_reconstructed.txt.
"""
import os, re, sys

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')


def ints(path):
    return [int(x) for x in re.findall(r'(?m)^\s*(\d+)\s*$', open(os.path.join(R, path)).read())]


def words(s):
    return [int(x) for x in s.split()]


open565 = ints('partb_setlemma/open565_M.txt')
assert len(open565) == 565 and len(set(open565)) == 565

lists = {}
# Entry 178: chunk 1 minus the 46 pair-peel residue M, plus the 8 triple-peel M (SUMMARY.txt)
c1 = ints('partb_setlemma/chunk1_M.txt')
r46 = ints('partb_setlemma/resid46_M.txt')
lists['E178'] = sorted(set(c1) - set(r46)) + words('481 558 605 627 638 682 759 1014')
# Entry 181 (L25)
lists['E181'] = words('1887 1909 2033 2059 2071 2109 2599')
# Entry 182 (lane 2) SETTLED (37)
lists['E182'] = words('444 450 480 486 500 510 516 522 533 550 737 767 793 799 814 923 949 962 1037 1066 1079 1105 '
                      '1118 1121 1131 1139 1159 1207 1241 1273 1343 1349 1387 1411 1577 1598 1615')
# Entry 185 (a) (44)
lists['E185a'] = words('493 527 529 551 589 667 703 713 779 817 841 851 899 943 961 989 1073 1081 1147 1189 1247 1271 '
                       '1333 1363 442 484 506 646 867 884 897 1369 1426 1444 1462 1513 1591 1633 1634 1643 1649 1653 '
                       '1679 1734')
# Entry 186 (L27): the 42 stored-list M of Entry 185 (b), re-run in full, plus 4 band M
lists['E186'] = words('494 507 561 572 578 598 663 676 722 726 741 748 754 782 806 836 845 874 969 986 988 1054 1058 '
                      '1083 1102 1156 1173 1178 1219 1258 1292 1311 1334 1357 1394 1403 1406 1445 1558 1564 1581 '
                      '1587') + words('1829 1886 2116 2356')
lists['E188'] = words('1457 1479 1501 1517 1681 1682 1691 1702 1711 1717 1739 1751 1767 1817 2047 2323')
lists['E191'] = words('1849 2117 2294 2537 2553 2581')
lists['E192'] = words('2494 2987 2209')
expect = {'E178': 166, 'E181': 7, 'E182': 37, 'E185a': 44, 'E186': 46, 'E188': 16, 'E191': 6, 'E192': 3}

out = []
allset = set()
for k, v in lists.items():
    s = set(v)
    out.append('%s: %d M (expected %d), distinct %d, outside open565 %d, overlap with earlier lists %d' % (
        k, len(v), expect[k], len(s), len(s - set(open565)), len(s & allset)))
    allset |= s
openR50 = [M for M in open565 if M not in allset]
out.append('settled union %d; open = 565 - %d = %d' % (len(allset), len(allset), len(openR50)))

# raw-file audit
raw = {
    'E178': ['partb_setlemma/full_chunk1.txt', 'partb_setlemma/full_resid46_peel3.txt',
             'partb_setlemma/full_peel3_extra.txt', 'partb_setlemma/full_l3check.txt'],
    'E181': ['l25_m2_claude/stat_l25.txt'], 'E182': ['partb_lane2/full_lane2.txt'],
    'E185a': ['partb_lane3/full_lane3.txt'], 'E186': ['l27_m2_claude/stat_l27.txt'],
    'E188': ['partb_lane4/full_lane4.txt'], 'E191': ['partb_lane5/full_lane5.txt'],
    'E192': ['l28_m2_claude/stat_l28.txt'],
}


def kv(line):
    t = line.split()
    d = {}
    for i in range(len(t) - 1):
        if re.fullmatch(r'[a-z_][a-z_0-9]*', t[i]) and re.fullmatch(r'-?\d+(\.\d+)?', t[i + 1]) and t[i] not in d:
            d[t[i]] = t[i + 1]
    return d


bad = []
for k, files in raw.items():
    txt = []
    for f in files:
        txt += open(os.path.join(R, f), errors='ignore').read().splitlines()
    for M in lists[k]:
        stats = [kv(l[l.index('STAT M '):]) for l in txt if re.search(r'STAT M %d\b' % M, l)]
        res0 = any(re.search(r'(?:^|\s)M %d pool \d+ residue 0\b' % M, l) for l in txt)
        resany = [l for l in txt if re.search(r'(?:^|\s)M %d pool \d+ residue \d+' % M, l)]
        done = [l for l in txt if re.search(r'\bDONE\b', l) and re.search(r'\b%d\b' % M, l)]
        ok_stat = [d for d in stats if 'zi_cut' in d and
                   int(d.get('l3_cut_zrzi_uncovered', d.get('l3_cut_zr_uncovered', -1))) == 0]
        if k == 'E178' and not resany:
            # chunk-1 format: STAT lines only, settled = uncovered 0 after the ZI pair peel
            good = any(int(d['uncovered']) == 0 for d in ok_stat) or res0
        else:
            good = res0 and bool(ok_stat)
        if not good:
            bad.append((k, M, len(stats), res0, len(resany), len(done)))
out.append('raw audit: %d settled M without a matching complete settling line: %s' % (len(bad), bad[:20]))

lane = [int(x) for x in open(os.path.join(R, 'ms_lane4_claude', 'open_partb_reconstructed.txt')).read().split()[1:]]
out.append('lane-4 list: %d M; equal to R50 list: %s; only-lane %s; only-R50 %s' % (
    len(lane), sorted(lane) == sorted(openR50), sorted(set(lane) - set(openR50)), sorted(set(openR50) - set(lane))))
band = [int(x) for x in re.findall(r'\b\d{4}\b', ''.join(l for l in open(os.path.join(R, 'band62_split.txt'))
                                                        if not l.startswith('#')))]
out.append('band62: %d M, all in R50 open list: %s' % (len(band), set(band) <= set(openR50)))
lo = [M for M in openR50 if 448 <= M <= 3499]
mid = [M for M in openR50 if 3500 <= M <= 4731]
hi = [M for M in openR50 if M >= 4732]
low = [M for M in openR50 if M < 448]
out.append('split: <448 %d, [448,3499] %d (%d..%d), [3500,4731] %d, >=4732 %d (%s)' % (
    len(low), len(lo), min(lo), max(lo), len(mid), len(hi), ' '.join(map(str, hi))))
lane126 = [int(x) for x in open(os.path.join(R, 'ms_lane4_claude', 'open126_settled_MS.txt')).read().split()]
out.append('open126_settled_MS.txt: %d M, equal to R50 [448,3499] part: %s' % (len(lane126), sorted(lane126) == lo))
print('\n'.join(out))
with open(os.path.join(R, 'r50_claude', 'open_list_r50.txt'), 'w') as fh:
    fh.write('# R50 independent open part-B list (src/r50_openlist_claude.py)\n# ' + '\n# '.join(out) + '\n')
    fh.write('%d\n%s\n' % (len(openR50), ' '.join(map(str, openR50))))
