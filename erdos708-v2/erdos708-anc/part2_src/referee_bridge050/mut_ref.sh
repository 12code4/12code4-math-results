#!/bin/bash
# Referee 2026-12-09: mutants of a scratch copy of cert2g.c (run in a scratch dir, never in the repo).
# usage: bash mut_ref.sh /path/to/cert2g.c   -> builds m1..m12, p1..p5 in the current directory
set -u; cp "$1" base.c
mk() { name=$1; shift; cp base.c $name.c; python3 - "$name.c" "$@" <<'PY'
import sys
p=sys.argv[1]; old=sys.argv[2]; new=sys.argv[3]
s=open(p).read(); assert s.count(old)==1, (p, s.count(old)); s=s.replace(old,new); open(p,'w').write(s)
PY
gcc -O2 -o $name $name.c -lm || echo BUILD FAIL $name; }
mk m1 'll add = M / x - ac[j];' 'll add = (M + x - 1) / x - ac[j];'                     # optimistic window count (CNT)
mk m2 'else v = (int)cdivl(M, lcml(a, b));' 'else v = (int)(M / lcml(a, b));'           # optimistic small-small overlap
mk m3 'for (int d = M / (r + 1) + 1; d <= M; d++) {' 'for (int d = M / (r + 1) + 2; d <= M; d++) {'  # (equivalent mutant)
mk m4 'if (nWst > 0 && nVst >= 3) {' 'if (nWst > 0 && nVst >= 4) {'                       # skip |V| = 3
mk m5 'll E2p = E2V < n ? E2V : n;' 'll E2p = 0; (void)E2V;'                              # drop E2 demand
mk m6 '{ ll w = cdivl(M, lcml(bval[i], bval[j]));' '{ ll w = M / lcml(bval[i], bval[j]);' # optimistic big-big overlap
mk m7 'BC[(size_t)k * nb + i] = (int)cdivl(M, lcml(bval[i], sm[k]));' 'BC[(size_t)k * nb + i] = (int)(M / lcml(bval[i], sm[k]));'
mk m8 'abuf[x] = (ll)(8 + et) * 4 * ellb[i] - 8LL * th * bmu[i] - 32LL * bev[i]; }' 'abuf[x] = (ll)(8 + et) * 4 * ellb[i] - 32LL * bev[i]; }'
mk m9 'll cap2 = e2 + FB; if (cap2 > n) cap2 = n;' 'll cap2 = e2; if (cap2 > n) cap2 = n;'   # unsound prune
mk m10 'rtest(1, W, M / v, T1s[v], sqedge[v])' 'rtest(1, W, M / v + 1, T1s[v], sqedge[v])'
mk m11 'if (y == z) sqedge[y] = 1;' 'if (y == z) sqedge[y] = 0;'
mk m12 'll val = get_phi(th, nW) - 2 * Ew + 2 * UW' 'll val = get_phi(th, nW) + 2 * UW'
mk p1 'for (int i = 0; i < nb; i++) { bL[i] = M / bval[i]; Etot += bev[i]; }' 'for (int i = 0; i < nb; i++) { bL[i] = M / bval[i] - 1; Etot += bev[i]; }'
mk p2 '{ ll w = cdivl(M, lcml(bval[i], bval[j]));' '{ ll w = cdivl(M, lcml(bval[i], bval[j])) + 1;'
mk p3 'for (int i = 0; i < nb; i++) { bL[i] = M / bval[i]; Etot += bev[i]; }' 'for (int i = 0; i < nb; i++) { bL[i] = 0; Etot += bev[i]; }'
mk p4 'bmu[h]++;' 'bmu[h] += 2;'
mk p5 'll add = M / x - ac[j];' 'll add = M / x - ac[j] - 1;'
