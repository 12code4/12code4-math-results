"""Referee comparison of the g7f pipeline with the independent checker rv7_brute
(notes/review-g7-2026-11-claude.md §4).

  python3 rv7_compare.py BRUTE_FILE [--nomax] [--noT] [--noUB] [--sampleT=N]

BRUTE_FILE: lines "a1 ... an maxh K nodes N" written by `rv7_brute max`.
Checks, for every set:
  (a) g7f_window --max (exact max_t h_cap, no W' term) equals K           [stage 2 as an exact solver]
  (b) g7f_window T=K-1 (production mode, W' tail on) answers FAIL, and T=K answers OK
      [soundness of the Lemma BB node bound: an OK at T = K-1 would certify a false statement]
  (c) UB(A) of g7f_enum.c (Lemma PB, via rv7_ub_harness) is >= K            [window-free bound]
Prints the counts and every mismatch.  Needs the binaries g7f_window, rv7_ub_harness in this dir.
"""
import sys, os, subprocess
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))


def run(exe, args, text):
    return subprocess.run([os.path.join(HERE, exe)] + args, input=text, capture_output=True,
                          text=True, check=True).stdout


def main():
    path = sys.argv[1]
    flags = set(sys.argv[2:])
    sets = []
    for l in open(path):
        p = l.split()
        if 'maxh' not in p:
            continue
        i = p.index('maxh')
        sets.append((tuple(int(x) for x in p[:i]), int(p[i + 1])))
    dist = defaultdict(int)
    for _, k in sets:
        dist[k] += 1
    print(f"# {path}: {len(sets)} sets; maxh distribution {sorted(dist.items())}", flush=True)
    text = ''.join('S ' + ' '.join(map(str, A)) + '\n' for A, _ in sets)
    bad = 0
    if '--nomax' not in flags:
        out = [l for l in run('g7f_window', ['9', '--max'], text).splitlines() if 'max_hcap' in l]
        assert len(out) == len(sets)
        mism = [(A, K, l) for (A, K), l in zip(sets, out) if int(l.split('max_hcap')[1].split()[0]) != K]
        print(f"(a) --max vs brute: {len(sets) - len(mism)} equal, {len(mism)} mismatches", flush=True)
        for m in mism[:20]:
            print("   MISMATCH", m)
        bad += len(mism)
    if '--noT' not in flags:
        byK = defaultdict(list)
        for A, K in sets:
            byK[K].append(A)
        cap = [int(f.split('=')[1]) for f in flags if f.startswith('--sampleT=')]
        if cap:     # fixed-seed sample of at most cap sets per value of maxh (all sets of smaller groups)
            import random
            random.seed(708)
            for K in byK:
                if len(byK[K]) > cap[0]:
                    byK[K] = random.sample(byK[K], cap[0])
        for K in sorted(byK):
            grp = byK[K]
            t = ''.join('S ' + ' '.join(map(str, A)) + '\n' for A in grp)
            for T, want in ((K - 1, 'FAIL'), (K, 'OK')):
                if T < 1:
                    continue
                out = [l for l in run('g7f_window', [str(T)], t).splitlines() if l.startswith('S ')]
                assert len(out) == len(grp)
                wrong = [l for l in out if f' {want} ' not in l]
                print(f"(b) maxh {K}: g7f_window T={T} (W' on): {len(grp) - len(wrong)}/{len(grp)} {want}", flush=True)
                for w in wrong[:10]:
                    print("   UNEXPECTED", w)
                if want == 'FAIL':
                    bad += len(wrong)     # an OK here would be unsound
    if '--noUB' not in flags:
        out = run('rv7_ub_harness', [], ''.join(' '.join(map(str, A)) + f' maxh {K}\n' for A, K in sets)).splitlines()
        assert len(out) == len(sets)
        viol, slack = [], defaultdict(int)
        for l in out:
            p = l.split()
            K, ub = int(p[p.index('maxh') + 1]), int(p[p.index('ub') + 1])
            slack[ub - K] += 1
            if ub < K:
                viol.append(l)
        print(f"(c) UB >= maxh: {len(out) - len(viol)} hold, {len(viol)} violations; UB - maxh distribution {sorted(slack.items())}")
        for v in viol[:20]:
            print("   VIOLATION", v)
        bad += len(viol)
    print(f"# total unsound mismatches: {bad}")
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
