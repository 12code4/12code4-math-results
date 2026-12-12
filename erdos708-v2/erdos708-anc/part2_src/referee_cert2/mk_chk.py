#!/usr/bin/env python3
"""Referee (2026-12-05): build cert2chk.c = band055/cert2.c + run-time assertions of every shortcut it takes.
Each insertion anchor must occur exactly once.  Checks (counted, abort on failure):
 A  child loop: INADM <=> some w in W divides x_j; ac[j] == sum_w ceil(M/lcm(x_j,w)) (cert.c's gcd code)
 B  every Lemma-S2 skip: build V_j exactly as cert.c, call cert.c's rtest -> must be 'S' when |V_j|>=3, cert.c's prune
    test must hold, |V_j| == cert2's count, and de + F(W_j, j+1) <= PV + suf[j+1] + Dp[j]; records margin==0 hits
 C  rtest: ellb (from BC) == cert.c's direct ell; OP == cert.c's double sum; for EVERY one of the 25 trials of every
    (C) phase: exact min (full max flow) m satisfies 2m >= sum min(0, 2a-32 O_x) (Lemma Q), and Q-pass => exact pass
 D  addlog: line bytes == cert.c's sprintf line
Usage: mk_chk.py cert2.c out.c"""
import sys, hashlib
src = open(sys.argv[1]).read()
assert hashlib.sha256(src.encode()).hexdigest() == '569a2913dcc13012c1787b248b5d0770098df0c7e67406c7a947719dc34dd99b'
def rep(old, new):
    global src
    assert src.count(old) == 1, ('anchor', old)
    src = src.replace(old, new)
# globals for counters
rep('static unsigned long long nQpass = 0, nExact = 0;',
    'static unsigned long long nQpass = 0, nExact = 0;\n'
    'static unsigned long long ckA = 0, ckB = 0, ckBeq = 0, ckBs = 0, ckC = 0, ckCtr = 0, ckCqfail_ex = 0, ckD = 0, ckCfall = 0;\n'
    '#define FAIL(...) do { fprintf(stderr, "CHECK FAILED n=%d M=%d: ", n, M); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\\n"); exit(9); } while (0)\n')
# C: ellb and OP
rep('''    for (int i = 0; i < nb; i++) {
        ll l = ellb[i];''',
'''    for (int i = 0; i < nb; i++) { ll l2 = bL[i]; for (int k = 0; k < nW; k++) l2 -= cdivl(M, lcml(bval[i], Wv[k]));
        if (l2 != ellb[i]) FAIL("ellb %d", i); }
    for (int i = 0; i < nb; i++) {
        ll l = ellb[i];''')
rep('''    ll need = n + E2p + Etot - UW;''',
'''    { ll OP2 = 0; for (int x = 0; x < np; x++) { ll ox = 0; for (int y = 0; y < np; y++) if (x != y) ox += bo[(size_t)pids[x] * nb + pids[y]];
          if (ox != Orow[x]) FAIL("Orow"); OP2 += ox; } if (OP2 != OP) FAIL("OP"); ckC++; }
    ll need = n + E2p + Etot - UW;''')
rep('''            if (pass == 0) {   /* Lemma Q: min_R [sum_R a - 32 sum_{i<j in R} o] >= (1/2) sum_x min(0, 2 a_x - 32 Orow[x]) */
                ll q = 2 * cst; for (int x = 0; x < np; x++) { ll t = 2 * abuf[x] - 32 * Orow[x]; if (t < 0) q += t; }''',
'''            if (pass == 0) {   /* Lemma Q: min_R [sum_R a - 32 sum_{i<j in R} o] >= (1/2) sum_x min(0, 2 a_x - 32 Orow[x]) */
                ll q = 2 * cst; for (int x = 0; x < np; x++) { ll t = 2 * abuf[x] - 32 * Orow[x]; if (t < 0) q += t; }
                { ll mex = min_quad(np, abuf, pids, 32); ckCtr++;
                  if (2 * mex < q - 2 * cst) FAIL("Lemma Q bound above exact min");
                  ll mst = min_quad_s(np, abuf, pids, 32, -cst); int expass = (mst + cst >= 0);
                  if ((mex + cst >= 0) != expass) FAIL("early stop disagrees with exact");
                  if (q >= 0 && !expass) FAIL("Q pass but exact fails");
                  if (q < 0 && expass) ckCqfail_ex++; }''')
rep('''            } else { nExact++;''', '''            } else { nExact++; if (tr == -1) ckCfall++;''')
# D: addlog
rep('''    linebuf[p++] = ':'; linebuf[p++] = r; linebuf[p] = 0;''',
'''    linebuf[p++] = ':'; linebuf[p++] = r; linebuf[p] = 0;
    { static char ref[1 << 16]; int q = sprintf(ref, "%s:", kind);
      for (int k = 0; k < nW; k++) q += sprintf(ref + q, k ? ",%d" : "%d", W[k]);
      q += sprintf(ref + q, ":"); for (int k = 0; k < nV; k++) q += sprintf(ref + q, k ? ",%d" : "%d", tmp[k]);
      sprintf(ref + q, ":%c", r); if (strcmp(ref, linebuf)) FAIL("formatter"); ckD++; }''')
# A: child loop
rep('''        if (ac[j] >= INADM) continue;    /* some w in W divides x_j (cert.c: x % w == 0) */''',
'''        { int x = sm[j], ok = 1; for (int k = 0; k < nWst; k++) if (x % sm[Wst[k]] == 0) { ok = 0; break; }
          if (ok != (ac[j] < INADM)) FAIL("INADM");
          if (ok) { ll a2 = 0; for (int k = 0; k < nWst; k++) a2 += cdivl(M, lcml(x, sm[Wst[k]])); if (a2 != ac[j]) FAIL("acc"); }
          ckA++; }
        if (ac[j] >= INADM) continue;    /* some w in W divides x_j (cert.c: x % w == 0) */''')
# B: S2 skip
rep('''            if (LB + add >= base + bnd) {
                nodes++; nskip++;''',
'''            if (LB + add >= base + bnd) {
                {   /* replay cert.c's child */
                    int v0 = nVst; ll de = 0, dt = 0;
                    for (ll y = x; y < 2 * n; y += x) {
                        if (!T1s[y]) continue; int u = sidx[y]; if (inV[u]) continue;
                        inV[u] = 1; Vst[nVst++] = u; dt += T1s[y];
                        for (int q = eoff[u]; q < eoff[u + 1]; q++) { int z = elist[q];
                            if (z == u) de++; else if (inV[z]) { de++; dt--; } } }
                    Wst[nWst++] = j;
                    ll LBj = LB + add, e2j = e2 + de;
                    if (nVst >= 3) { for (int k = 0; k < nWst; k++) Wvals[k] = sm[Wst[k]];
                        if (rtest(nWst, Wvals, LBj, tV + dt, e2j) != 'S') FAIL("S2 child not S"); ckBs++; }
                    ll FBj = Fbound(j + 1); ll c2 = e2j + FBj; if (c2 > n) c2 = n;
                    if (!(LBj >= n + c2 + Etot)) FAIL("S2 child not pruned");
                    if (de + FBj > PV + suf[j + 1] + Dp[j]) FAIL("S2 inequality");
                    if (LB + add == base + bnd) ckBeq++;
                    int nvchk = nVst;
                    nWst--; while (nVst > v0) inV[Vst[--nVst]] = 0;
                    { int nv = nVst; for (int y = x; y < 2 * n; y += x) if (T1s[y] && !inV[sidx[y]]) nv++; if (nv != nvchk) FAIL("nv"); }
                    ckB++;
                }
                nodes++; nskip++;''')
# report
rep('''        if (stats) {''',
'''        fprintf(stderr, "CHK\\t%d\\t%d\\t%d\\tA=%llu B=%llu Beq=%llu Bs=%llu C=%llu Ctrials=%llu Cqfail_expass=%llu Cfallback=%llu D=%llu\\n",
                n, M, mask, ckA, ckB, ckBeq, ckBs, ckC, ckCtr, ckCqfail_ex, ckCfall, ckD);
        ckA = ckB = ckBeq = ckBs = ckC = ckCtr = ckCqfail_ex = ckCfall = ckD = 0;
        if (stats) {''')
open(sys.argv[2], 'w').write(src)
print('ok', hashlib.sha256(src.encode()).hexdigest())
