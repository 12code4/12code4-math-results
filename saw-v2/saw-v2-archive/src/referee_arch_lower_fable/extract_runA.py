"""Extract the certificate blocks ("=== certificate NAME W=..." up to "=== raw tail") from the raw
Actions output results/bridges_per_actions_run38831424434_A.txt (on main) into separate files.
Usage: python extract_runA.py RUNA.txt OUTDIR
"""
import re
import sys

src, out = sys.argv[1], sys.argv[2]
lines = open(src, encoding='utf-8', errors='replace').read().splitlines()
blocks, cur = {}, None
for k, ln in enumerate(lines):
    m = re.match(r'=+ certificate (\S+) W=(\d+)', ln)
    if m:
        cur = (m.group(1), int(m.group(2)), k + 1)
        blocks[cur] = []
        continue
    if ln.startswith('=================== raw tail'):
        cur = None
        continue
    if cur is not None:
        blocks[cur].append(ln)
for (name, W, start), bl in blocks.items():
    fn = f'{out}/cert_{name}_W{W}_run38831424434.txt'
    with open(fn, 'w', encoding='utf-8') as fh:
        fh.write('# extracted by the Fable referee from main b324092:problems/saw-connective/results/'
                 f'bridges_per_actions_run38831424434_A.txt, lines {start + 1}-{start + len(bl)}\n')
        fh.write('# (Actions run 38831424434, commit c51d4b8 of wip/arch-saw-lower)\n')
        fh.write('\n'.join(bl) + '\n')
    print(fn, len(bl), 'lines; CERT', sum(l.startswith('CERT') for l in bl), 'LOW',
          sum(l.startswith('LOW') for l in bl), 'V', sum(l.startswith('V ') for l in bl))
