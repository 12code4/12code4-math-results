import re, sys, collections, os
base = sys.argv[1]
files = ['erdos708v2.tex', 'part2.tex'] + ['rows/' + f for f in ['rowsG1.tex', 'rowsGq.tex', 'rowsG2.tex', 'rowsG3.tex', 'rowsS22.tex']]
labels = collections.defaultdict(list); refs = []; cites = []; bib = set()
for f in files:
    for ln, line in enumerate(open(os.path.join(base, f)), 1):
        code = re.split(r'(?<!\\)%', line)[0]
        for m in re.finditer(r'\\label\{([^}]*)\}', code): labels[m.group(1)].append((f, ln))
        for m in re.finditer(r'\\(?:ref|eqref|pageref|autoref|cref|Cref)\{([^}]*)\}', code):
            for r in m.group(1).split(','): refs.append((r.strip(), f, ln))
        for m in re.finditer(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', code):
            for r in m.group(1).split(','): cites.append((r.strip(), f, ln))
        for m in re.finditer(r'\\bibitem(?:\[[^\]]*\])?\{([^}]*)\}', code): bib.add(m.group(1))
dup = {k: v for k, v in labels.items() if len(v) > 1}
print('labels', len(labels), 'duplicates', dup)
print('unresolved refs', [(r, f, l) for r, f, l in refs if r not in labels])
print('unresolved cites', [(r, f, l) for r, f, l in cites if r not in bib])
s22 = [l for l in labels if l.startswith('r22:')]
used = set(r for r, _, _ in refs)
print('r22 labels never referenced:', [l for l in s22 if l not in used])
print('refs into r22 from outside rowsS22:', sorted(set((r, f) for r, f, _ in refs if r.startswith('r22:') and 'S22' not in f)))
