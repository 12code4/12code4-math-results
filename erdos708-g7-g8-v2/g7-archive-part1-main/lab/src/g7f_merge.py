"""Merge and check the outputs of several g7f_run.py jobs (notes/g7-2026-11-claude.md §8).

  python src/g7f_merge.py MLO MHI PREFIX1 [PREFIX2 ...]

Each PREFIX is a g7f_run.py output prefix (PREFIX.win.txt and PREFIX.enum.txt must exist).
Checks, for every M in [MLO, MHI]:
  * M is covered either by one unsplit line "M <M> residue ..." or by a complete set of parts
    "M <M> part K/N ..." for K = 0..N-1 (one N per M, no duplicates); a prime M needs no line
    (R(M) is empty by (L1));
  * the stage-1 census residue of M (from the .enum.txt files) is the same in every job that ran M,
    and equals the sum of the part residues;
  * FAIL = CAP = 0 everywhere, and OK = residue on every line.
Prints one line per M and a verdict; exit status 0 iff everything checks.
"""
import sys, re


def main():
    Mlo, Mhi, prefs = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]
    lines = {}      # M -> list of (K, N, residue, ok, fail, cap, nodes, wall, file)
    census = {}     # M -> set of census residue values
    errors = []
    for pf in prefs:
        win = open(pf + '.win.txt').read().splitlines()
        if not any(l.startswith('# COMPLETED') for l in win):
            errors.append(f"{pf}: no COMPLETED line (job killed?); its M lines are still used")
        for l in win:
            m = re.match(r'M (\d+)( part (\d+)/(\d+))? residue (\d+) OK (\d+) FAIL (\d+) CAP (\d+) nodes (\d+) '
                         r'maxnodes \d+ wall ([\d.]+)', l)
            if m:
                M = int(m.group(1))
                K, N = (int(m.group(3)), int(m.group(4))) if m.group(2) else (0, 1)
                lines.setdefault(M, []).append((K, N, int(m.group(5)), int(m.group(6)), int(m.group(7)),
                                                int(m.group(8)), int(m.group(9)), float(m.group(10)), pf))
        for l in open(pf + '.enum.txt'):
            m = re.match(r'M (\d+) .* residue (\d+) ', l)
            if m:
                census.setdefault(int(m.group(1)), set()).add(int(m.group(2)))
    tot_res, tot_wall, ok_all = 0, 0.0, True
    for M in range(Mlo, Mhi + 1):
        L = lines.get(M, [])
        isprime = M > 1 and all(M % d for d in range(2, int(M ** 0.5) + 1))
        if not L and isprime:
            print(f"M {M}: prime, residue 0 by (L1) ok")
            continue
        if not L:
            print(f"M {M}: MISSING"); ok_all = False; continue
        Ns = {x[1] for x in L}
        Ks = sorted(x[0] for x in L)
        c = census.get(M, set())
        if not c and isprime:
            c = {0}     # stage 1 prints no census line for a prime M (L1: nothing to enumerate)
        res = sum(x[2] for x in L)
        bad = []
        if len(Ns) != 1:
            bad.append(f"mixed N {sorted(Ns)}")
        elif Ks != list(range(next(iter(Ns)))):
            bad.append(f"parts {Ks} of N={next(iter(Ns))}")
        if len(c) != 1:
            bad.append(f"census residue values {sorted(c)}")
        elif res != next(iter(c)):
            bad.append(f"sum of part residues {res} != census {next(iter(c))}")
        for (K, N, r, ok, fail, cap, nodes, wall, pf) in L:
            if fail or cap or ok != r:
                bad.append(f"part {K}/{N} in {pf}: OK {ok} FAIL {fail} CAP {cap} residue {r}")
        tot_res += res
        tot_wall += sum(x[7] for x in L)
        print(f"M {M}: residue {res} parts {len(L)} wall {sum(x[7] for x in L):.0f}s" + (" BAD: " + "; ".join(bad) if bad else " ok"))
        if bad:
            ok_all = False
    for e in errors:
        print("note:", e)
    print(f"# MERGE M in [{Mlo},{Mhi}]: residue sets {tot_res}, stage wall {tot_wall:.0f}s, verdict "
          + ("ALL CERTIFIED (h <= T on every window for every residue set)" if ok_all else "NOT CERTIFIED"))
    return 0 if ok_all else 1


if __name__ == '__main__':
    sys.exit(main())
