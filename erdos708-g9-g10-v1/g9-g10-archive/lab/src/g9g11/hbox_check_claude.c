/* hbox_check_claude.c -- independent exact checker for Erdos #708 window covers.
 * Claude, 2026-12-13.  Written from scratch for the g(9) middle band; shares no code with
 * g7f_window2.c or refg8_hexact_m2_claude.c.
 *
 *   gcc -O2 -march=native -o hbox hbox_check_claude.c
 *   ./hbox T [--part K N] [--order big|small] < sets.txt
 *
 * Input: one set per line, "a1 a2 ... an" (lines starting with '#' or empty are skipped; a line
 * "D ..." is skipped too, so the D files cannot be fed by mistake).  For each set A with M = max A
 * it decides whether h(A, I) <= T for every window I of M consecutive positive integers, where
 * h(A, I) = min |C|, C subset I, prod A | prod C.
 *
 * Method (all statements are proved in notes/hbox-checker-2026-12-13-claude.md):
 *  (P) h depends only on N = prod A = prod p^e_p and on the capped valuations
 *      w_p(x) = min(v_p(x), e_p) of the window elements.  For a window {s, ..., s+M-1}
 *      the capped p-valuations are a function of s mod p^e_p, and by CRT every tuple of
 *      residues (s mod p^e_p)_p occurs.  h is nonincreasing when valuations increase pointwise,
 *      so the maximum over windows is attained on the per-prime MINIMAL patterns, enumerated by
 *      the digit tree below.
 *  (B) Search over primes in a fixed order.  At a node (patterns fixed for primes in S) take an
 *      exact minimum cover C of prod_{p in S} p^e_p (dynamic programming over capped demand
 *      vectors), and for each unassigned q compute need_q(C) = max over patterns of q of the
 *      least number of window positions outside C whose q-valuations, added to C's, reach e_q
 *      (greedy by valuation, exact for one prime).  Then every completion has
 *      h <= |C| + sum_q need_q(C); if that is <= T the node is safe.
 *  (L) At a full assignment the exact DP minimum is compared with T; > T is reported as FAIL with
 *      the residues of the window start.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXM 2048
#define MAXP 12
#define MAXPAT 4096
#define MAXSTATE 200000

static int T;
static int M, np;
static int P[MAXP], E[MAXP];
static int npat[MAXP];
static unsigned char *pat[MAXP];           /* pat[k][j*M + i] = capped v_p(s+i) for pattern j */
static long long patres[MAXP][MAXPAT];
static int *plist[MAXP];                   /* per pattern: positions with v>0, valuation descending */
static int *pstart[MAXP];                  /* pstart[k][j]..pstart[k][j+1] */     /* s mod p^depth for the pattern */
static int patdep[MAXP][MAXPAT];           /* depth (number of digits fixed) */
static long long nodes, leaves, dnodes[MAXP+1], dprune[MAXP+1];
static int verbose;

/* ---------- minimal pattern enumeration (digit tree) ---------- */
static int cur_k;
static unsigned char vbuf[MAXM];
static void dig(long long res, long long pj, int j) {
    /* positions i with p^j | s+i, where s = res mod pj (pj = p^j) */
    int p = P[cur_k], e = E[cur_k];
    if (j == e) goto emit;
    {
        /* S_j = { i : (res + i) % pj == 0 } */
        int i0 = (int)((pj - res % pj) % pj);
        long long cnt = (i0 < M) ? (long long)(M - 1 - i0) / pj + 1 : 0;
        if (cnt < p) {
            /* a digit exists that makes none of the cnt consecutive quotients divisible by p:
               valuations on S_j are exactly j; this pattern is below every sibling. */
            goto emit;
        }
        for (int d = 0; d < p; d++) {
            long long nres = res + (long long)d * pj;
            long long npj = pj * p;
            /* mark positions with p^{j+1} | s+i */
            int k0 = (int)((npj - nres % npj) % npj);
            for (long long i = k0; i < M; i += npj) vbuf[i] = (unsigned char)(j + 1);
            dig(nres, npj, j + 1);
            for (long long i = k0; i < M; i += npj) vbuf[i] = (unsigned char)j;
        }
        return;
    }
emit:
    if (npat[cur_k] >= MAXPAT) { fprintf(stderr, "too many patterns for p=%d\n", p); exit(2); }
    {
        int idx = npat[cur_k]++;
        memcpy(pat[cur_k] + (size_t)idx * M, vbuf, M);
        patres[cur_k][idx] = res;
        patdep[cur_k][idx] = j;
    }
}

static void build_patterns(int k) {
    cur_k = k;
    npat[k] = 0;
    pat[k] = malloc((size_t)MAXPAT * M);
    memset(vbuf, 0, M);
    /* level 0: pj = 1, every position has p^0 | s+i; digit tree starts at j = 0 */
    dig(0, 1, 0);
    size_t tot = 0;
    for (int j = 0; j < npat[k]; j++) for (int i = 0; i < M; i++) if (pat[k][(size_t)j * M + i]) tot++;
    plist[k] = malloc((tot + 1) * sizeof(int));
    pstart[k] = malloc((npat[k] + 1) * sizeof(int));
    size_t w = 0;
    for (int j = 0; j < npat[k]; j++) {
        pstart[k][j] = (int)w;
        const unsigned char *v = pat[k] + (size_t)j * M;
        for (int val = E[k]; val >= 1; val--)
            for (int i = 0; i < M; i++) if (v[i] == val) plist[k][w++] = i;
    }
    pstart[k][npat[k]] = (int)w;
}

/* ---------- exact min cover by DP over capped demand vectors ---------- */
static int S_list[MAXP], nS;
/* distinct vectors with multiplicity */
static int nv, vcount[MAXM], vpos[MAXM][MAXM / 2 + 1];
static unsigned char vec[MAXM][MAXP];

static int mulS[MAXP];
static int nstates;

static unsigned char digit[MAXSTATE][MAXP];
static int capS[MAXP];
static inline int encode_add(int st, const unsigned char *v) {
    int r = st;
    const unsigned char *dg = digit[st];
    for (int t = 0; t < nS; t++) {
        int d = dg[t] + v[t];
        if (d > capS[t]) d = capS[t];
        r += (d - dg[t]) * mulS[t];
    }
    return r;
}
static int cls_stamp[MAXSTATE], cls_id[MAXSTATE], stamp_now;

static unsigned char pos_mark[MAXM];
static int pos_list[MAXM];
static void collect_vectors(const int *pidx) {
    nstates = 1;
    for (int t = 0; t < nS; t++) { mulS[t] = nstates; capS[t] = E[S_list[t]]; nstates *= (E[S_list[t]] + 1); }
    if (nstates > MAXSTATE) { fprintf(stderr, "state space too big\n"); exit(2); }
    for (int st = 0; st < nstates; st++) {
        int x = st;
        for (int t = 0; t < nS; t++) { digit[st][t] = (unsigned char)(x % (capS[t] + 1)); x /= (capS[t] + 1); }
    }
    /* positions with some assigned valuation, in increasing order */
    int npos = 0;
    for (int t = 0; t < nS; t++) {
        int k = S_list[t], j = pidx[t];
        for (int z = pstart[k][j]; z < pstart[k][j + 1]; z++) {
            int i = plist[k][z];
            if (!pos_mark[i]) { pos_mark[i] = 1; pos_list[npos++] = i; }
        }
    }
    /* sort positions (small insertion sort keeps the class position lists ordered) */
    for (int x = 1; x < npos; x++) { int y = pos_list[x], z = x - 1; while (z >= 0 && pos_list[z] > y) { pos_list[z + 1] = pos_list[z]; z--; } pos_list[z + 1] = y; }
    stamp_now++;
    nv = 0;
    for (int q = 0; q < npos; q++) {
        int i = pos_list[q]; pos_mark[i] = 0;
        unsigned char v[MAXP]; int key = 0;
        for (int t = 0; t < nS; t++) { v[t] = pat[S_list[t]][(size_t)pidx[t] * M + i]; key += v[t] * mulS[t]; }
        int f;
        if (cls_stamp[key] == stamp_now) f = cls_id[key];
        else { f = nv++; cls_stamp[key] = stamp_now; cls_id[key] = f; memcpy(vec[f], v, nS); vcount[f] = 0; }
        vpos[f][vcount[f]++] = i;
    }
}

/* simple, safe reconstruction: rerun DP keeping full tables per item */
static int *dptab;  /* dptab[(a+1)*nstates + s] = dp after items 0..a */
static size_t dptabcap;
static int mincover_rec(const int *pidx, int *cover, int *ncover) {
    collect_vectors(pidx);
    size_t need = (size_t)(nv + 1) * nstates;
    if (need > dptabcap) { free(dptab); dptab = malloc(need * sizeof(int)); dptabcap = need; }
    for (int s = 0; s < nstates; s++) dptab[s] = 1 << 20;
    dptab[0] = 0;
    for (int a = 0; a < nv; a++) {
        int *pre = dptab + (size_t)a * nstates, *nxt = dptab + (size_t)(a + 1) * nstates;
        int cmax = vcount[a] < T + 1 ? vcount[a] : T + 1;
        for (int s = 0; s < nstates; s++) nxt[s] = pre[s];
        for (int s = 0; s < nstates; s++) {
            if (pre[s] >= (1 << 20)) continue;
            int st = s;
            for (int c = 1; c <= cmax; c++) {
                int ns = encode_add(st, vec[a]);
                if (pre[s] + c < nxt[ns]) nxt[ns] = pre[s] + c;
                if (ns == st) break;
                st = ns;
            }
        }
    }
    int best = dptab[(size_t)nv * nstates + nstates - 1];
    *ncover = 0;
    if (best >= (1 << 20)) return best;
    int st = nstates - 1;
    for (int a = nv - 1; a >= 0; a--) {
        int *pre = dptab + (size_t)a * nstates, *nxt = dptab + (size_t)(a + 1) * nstates;
        int target = nxt[st];
        if (pre[st] == target) continue;   /* item a not needed */
        int cmax = vcount[a] < T + 1 ? vcount[a] : T + 1;
        int found = 0;
        for (int s = 0; s < nstates && !found; s++) {
            if (pre[s] >= (1 << 20)) continue;
            int x = s;
            for (int c = 1; c <= cmax; c++) {
                x = encode_add(x, vec[a]);
                if (x == st && pre[s] + c == target) {
                    for (int z = 0; z < c; z++) cover[(*ncover)++] = vpos[a][z];
                    st = s; found = 1; break;
                }
            }
        }
        if (!found) { fprintf(stderr, "reconstruction failed\n"); exit(3); }
    }
    if (st != 0) { fprintf(stderr, "reconstruction did not reach 0\n"); exit(3); }
    return best;
}

/* need_q(C): max over patterns of q of the extra positions needed (stops early above budget) */
static unsigned char inC[MAXM];
static int need_q(int k, const int *cover, int nc, int budget) {
    int e = E[k], worst = 0;
    for (int i = 0; i < nc; i++) inC[cover[i]] = 1;
    for (int j = 0; j < npat[k]; j++) {
        const unsigned char *v = pat[k] + (size_t)j * M;
        int have = 0;
        for (int i = 0; i < nc; i++) have += v[cover[i]];
        if (have >= e) continue;
        int rem = e - have, u = 0;
        for (int z = pstart[k][j]; z < pstart[k][j + 1] && rem > 0; z++) {
            int i = plist[k][z];
            if (inC[i]) continue;
            rem -= v[i]; u++;
        }
        if (rem > 0) u = 1 << 20;
        if (u > worst) { worst = u; if (worst > budget) break; }
    }
    for (int i = 0; i < nc; i++) inC[cover[i]] = 0;
    return worst;
}

static int order[MAXP];
static int refl0[MAXPAT], use_refl = 1;
static long long nskip;
static int pidx_cur[MAXP];
static int failed;
static long long node_cap = 0;
static int capped = 0, auto_mode = 0;
static clock_t run_t0;
static long long prog_n1, prog_n2, prog_d1, prog_d2;   /* with --auto, node_cap is a time cap in ms per run */

static void search(int depth) {
    nodes++; dnodes[depth]++;
    if (verbose && (nodes & ((1<<16)-1)) == 0) {
        fprintf(stderr, "nodes %lld:", nodes);
        for (int t = 0; t <= np; t++) fprintf(stderr, " d%d=%lld/%lld", t, dnodes[t], dprune[t]);
        fprintf(stderr, "\n");
    }
    if (failed || capped) return;
    if (node_cap && (nodes & 63) == 0 && (double)(clock() - run_t0) / CLOCKS_PER_SEC > node_cap * 1e-3) { capped = 1; return; }
    nS = depth;
    for (int t = 0; t < depth; t++) S_list[t] = order[t];
    int cover[MAXM], nc = 0;
    int c;
    if (depth == 0) { c = 0; nc = 0; }
    else c = mincover_rec(pidx_cur, cover, &nc);
    if (depth == np) {
        leaves++;
        if (c > T) {
            failed = 1;
            printf(" FAIL h=%d window-start residues:", c);
            for (int t = 0; t < np; t++) {
                int k = order[t];
                long long pd = 1; for (int z = 0; z < patdep[k][pidx_cur[t]]; z++) pd *= P[k];
                printf(" s=%lld(mod %d^%d)", patres[k][pidx_cur[t]], P[k], patdep[k][pidx_cur[t]]);
                (void)pd;
            }
        }
        return;
    }
    if (c <= T) {
        int ub = c;
        for (int t = depth; t < np && ub <= T; t++) ub += need_q(order[t], cover, nc, T - ub);
        if (ub <= T) { dprune[depth]++; return; }   /* safe subtree */
    }
    int k = order[depth];
    for (int j = 0; j < npat[k] && !failed && !capped; j++) {
        /* reflection i -> M-1-i maps windows to windows (v_p(-x) = v_p(x)) and keeps h.  A tuple whose
           first pattern j has mirror image j' < j in the list is the mirror of a tuple below j'
           (other patterns mirrored, and if a mirrored pattern is not minimal it lies above a minimal
           one, which only raises h), so it is covered by the search below j'. */
        if (depth == 0 && use_refl && refl0[j] >= 0 && refl0[j] < j) { nskip++; continue; }
        pidx_cur[depth] = j;
        if (depth == 1) { if (j == 0) prog_d2 = 0; }
        search(depth + 1);
        if (!capped && !failed) { if (depth == 0) { prog_d1++; prog_d2 = 0; } else if (depth == 1) prog_d2++; }
        nS = depth;   /* restore */
        for (int t = 0; t < depth; t++) S_list[t] = order[t];
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: hbox T [--part K N] [--order big|small]\n"); return 1; }
    T = atoi(argv[1]);
    int partK = 0, partN = 1, small_first = 0; int user_order[MAXP], n_user = 0;
    for (int a = 2; a < argc; a++) {
        if (!strcmp(argv[a], "--part") && a + 2 < argc) { partK = atoi(argv[a + 1]); partN = atoi(argv[a + 2]); a += 2; }
        else if (!strcmp(argv[a], "-v")) verbose = 1;
        else if (!strcmp(argv[a], "--norefl")) use_refl = 0;
        else if (!strcmp(argv[a], "--auto")) auto_mode = 1;
        else if (!strcmp(argv[a], "--primes") && a + 1 < argc) {   /* comma list: these primes first */
            char *z = argv[++a];
            while (*z && n_user < MAXP) { user_order[n_user++] = (int)strtol(z, &z, 10); if (*z == ',') z++; }
        }
        else if (!strcmp(argv[a], "--order") && a + 1 < argc) { small_first = !strcmp(argv[a + 1], "small"); a++; }
    }
    char line[8192];
    int setno = -1;
    while (fgets(line, sizeof line, stdin)) {
        if (line[0] == '#' || line[0] == 'D' || line[0] == '\n') continue;
        long long a[64]; int n = 0;
        char *p = line, *q;
        int bad = 0;   /* input guards (referee P2-P4): too many numbers, numbers < 1 or >= MAXM, too many primes */
        if (!strchr(line, '\n') && !feof(stdin)) bad = 1;   /* line longer than the buffer */
        while (1) { long long x = strtoll(p, &q, 10); if (q == p) break; if (n < 64) a[n++] = x; else bad = 1; p = q; }
        if (n == 0) continue;
        setno++;
        if (setno % partN != partK) continue;
        M = 0;
        for (int i = 0; i < n; i++) { if (a[i] < 1 || a[i] >= MAXM) bad = 1; else if (a[i] > M) M = (int)a[i]; }
        if (bad) { printf("SET %d ERROR input line not accepted\n", setno); continue; }
        if (M >= MAXM) { printf("SET %d SKIP M too big\n", setno); continue; }
        /* factor prod A */
        np = 0;
        int ex[MAXM] = {0};
        for (int i = 0; i < n; i++) {
            long long x = a[i];
            for (long long d = 2; d * d <= x; d++) while (x % d == 0) { ex[d]++; x /= d; }
            if (x > 1) ex[x]++;
        }
        int npr = 0, emax = 0;
        for (int d = 2; d < MAXM; d++) if (ex[d]) { npr++; if (ex[d] > emax) emax = ex[d]; }
        if (npr > MAXP || emax > 200 || npr == 0) { printf("SET %d ERROR %s\n", setno, npr == 0 ? "product is 1" : "too many primes or exponent too big"); continue; }
        for (int d = 2; d < MAXM; d++) if (ex[d]) { P[np] = d; E[np] = ex[d]; np++; }
        clock_t t0 = clock();
        for (int k = 0; k < np; k++) build_patterns(k);
        /* candidate prime orders.  0: most patterns first (or fewest with --order small), then the
           user's primes moved to the front.  With --auto also: fewest first, most first, and for each
           prime q: q first, the rest fewest first.  Orders are tried round-robin with a time cap (0.3 s,
           growing 3x per round); the first run that finishes decides the set (any finished run is a
           complete search, so OK or FAIL from it is exact). */
        int cand[2 * MAXP + 4][MAXP], ncand = 0;
        for (int v = 0; v < 2; v++) {
            int *o = cand[ncand];
            int sf = v == 0 ? small_first : !small_first;
            for (int k = 0; k < np; k++) o[k] = k;
            for (int x = 0; x < np; x++) for (int y = x + 1; y < np; y++) {
                int kx = o[x], ky = o[y];
                int swap = sf ? (npat[ky] < npat[kx]) : (npat[ky] > npat[kx]);
                if (swap) { o[x] = ky; o[y] = kx; }
            }
            if (v == 0) {   /* user-given primes move to the front, in the given order */
                int pos = 0;
                for (int u = 0; u < n_user; u++)
                    for (int x = pos; x < np; x++) if (P[o[x]] == user_order[u]) {
                        int tmp = o[x]; memmove(o + pos + 1, o + pos, (x - pos) * sizeof(int)); o[pos++] = tmp; break;
                    }
            }
            ncand++;
            if (!auto_mode) break;
        }
        if (auto_mode) {
            int fewest[MAXP];   /* cand[1] or cand[0], whichever is fewest-first */
            memcpy(fewest, small_first ? cand[0] : cand[1], sizeof fewest);
            /* primes by exponent, largest first (ties: more patterns first) */
            int byexp[MAXP];
            for (int k = 0; k < np; k++) byexp[k] = k;
            for (int x = 0; x < np; x++) for (int y = x + 1; y < np; y++) {
                int kx = byexp[x], ky = byexp[y];
                if (E[ky] > E[kx] || (E[ky] == E[kx] && npat[ky] > npat[kx])) { byexp[x] = ky; byexp[y] = kx; }
            }
            ncand = 0;   /* the variants below come first; the two plain orders go last */
            int plain[2][MAXP]; memcpy(plain[0], cand[0], sizeof plain[0]); memcpy(plain[1], cand[1], sizeof plain[1]);
            for (int z = 0; z < np; z++) {
                int q = byexp[z];
                for (int var = 0; var < 2; var++) {
                    /* var 0: q, then the rest fewest-patterns first but the very fewest last;
                       var 1: q, then the rest fewest-patterns first */
                    int *o = cand[ncand++], pos = 0, last = -1;
                    o[pos++] = q;
                    if (var == 0) for (int x = 0; x < np; x++) if (fewest[x] != q) { last = fewest[x]; break; }
                    for (int x = 0; x < np; x++) if (fewest[x] != q && fewest[x] != last) o[pos++] = fewest[x];
                    if (last >= 0) o[pos++] = last;
                }
            }
            memcpy(cand[ncand++], plain[0], sizeof plain[0]);
            memcpy(cand[ncand++], plain[1], sizeof plain[1]);
        }
        /* --auto schedule.  Probe: every candidate order runs with a 1 s time cap.  From the probe
           each order gets a progress fraction (share of first-prime patterns finished, refined by
           the share of second-prime patterns finished under the current one) and an estimated
           total time = time used / progress.  Then repeatedly run the order with the smallest
           estimate, capped at twice that estimate; a capped run updates the estimate from its own
           progress.  Every finished run is a complete search, so its OK or FAIL is exact. */
        long long tot_nodes = 0;
        int used = -1;
        double est[2 * MAXP + 4];
        for (int ci = 0; ci < ncand; ci++) est[ci] = -1;
        for (int round = 0; used < 0; round++) {
            int ci; long long cap;
            if (!auto_mode) { ci = 0; cap = 0; }
            else if (round < ncand) { ci = round; cap = 1000; }
            else {
                ci = 0;
                for (int c2 = 1; c2 < ncand; c2++) if (est[c2] < est[ci]) ci = c2;
                cap = (long long)(2 * est[ci] * 1000); if (cap < 2000) cap = 2000;
            }
            memcpy(order, cand[ci], np * sizeof(int));
            int k0 = order[0];
            unsigned char *tmp = malloc(M);
            for (int j = 0; j < npat[k0]; j++) {
                refl0[j] = -1;
                const unsigned char *v = pat[k0] + (size_t)j * M;
                for (int i = 0; i < M; i++) tmp[i] = v[M - 1 - i];
                for (int j2 = 0; j2 < npat[k0]; j2++)
                    if (!memcmp(tmp, pat[k0] + (size_t)j2 * M, M)) { refl0[j] = j2; break; }
            }
            free(tmp);
            prog_n1 = 0;
            for (int j = 0; j < npat[k0]; j++) if (!(use_refl && refl0[j] >= 0 && refl0[j] < j)) prog_n1++;
            prog_n2 = np > 1 ? npat[order[1]] : 1;
            prog_d1 = 0; prog_d2 = 0;
            nskip = 0; capped = 0; node_cap = cap;
            nodes = leaves = 0; failed = 0; memset(dnodes,0,sizeof dnodes); memset(dprune,0,sizeof dprune);
            if (round == 0) {
                printf("SET %d M %d N=", setno, M);
                for (int k = 0; k < np; k++) printf("%s%d^%d[%d]", k ? "*" : "", P[k], E[k], npat[k]);
                fflush(stdout);
            }
            run_t0 = clock();
            search(0);
            tot_nodes += nodes;
            if (!capped) { used = ci; break; }
            double el = (double)(clock() - run_t0) / CLOCKS_PER_SEC;
            double pr = (prog_d1 + (double)prog_d2 / prog_n2) / (prog_n1 > 0 ? prog_n1 : 1);
            if (pr < 1e-6) pr = 1e-6;
            est[ci] = el / pr;
        }
        if (auto_mode) {
            printf(" order=");
            for (int t = 0; t < np; t++) printf("%s%d", t ? "," : "", P[order[t]]);
            printf(" totnodes=%lld", tot_nodes);
        }
        double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
        if (!failed) printf(" OK");
        printf(" nodes=%lld leaves=%lld mirrorskip=%lld t=%.2f\n", nodes, leaves, nskip, dt);
        fflush(stdout);
        for (int k = 0; k < np; k++) { free(pat[k]); free(plist[k]); free(pstart[k]); }
    }
    return 0;
}
