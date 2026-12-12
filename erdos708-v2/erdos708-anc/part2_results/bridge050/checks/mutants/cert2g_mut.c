/* MUTANT for a fail test: demand inflated by MUT in rtest only. Not for results. */
/* cert2.c: faster version of below_n0/pilot090/cert.c (commit 88fd6a02, sha256 411619e3...5cf4), same certificate,
 * same output format, and (by the argument of notes/cert2-claude-2026-12-05.md) the same output line at every (n, M, mask):
 * the same S/F/C/X counts, B&B node count and hash.  Changes (all in the CNT branch and bound, bit 32, and in rtest):
 *  (1) tables instead of gcd calls: CS[i][k] = ceil(M / lcm(x_i, x_k)) (or INADM if x_i | x_k) for small values and
 *      BC[k][b] = ceil(M / lcm(b, x_k)) for big classes; per-depth running sums acc_d[k] = sum_{w in W} CS[w][k];
 *  (2) leaf-child shortcut (note, Lemma S2): a child j whose own Lemma-F prune test is implied by the parent's data
 *      (LB + add_j >= n + Etot + min(n, e2 + suf[j+1] + PV + Dp[j])) is a pruned all-S leaf in cert.c; cert2 counts it
 *      (nodes + 1, S + 1 if |V'| >= 3) without building V' or calling rtest/Fbound;
 *  (3) in the (C) test, a cheap sound lower bound on the min-cut value (note, Lemma Q), the exact cut only if it fails;
 *      the O_P sum by subtracting the few classes outside P from precomputed row sums;
 *  (4) the log hash with a hand-written integer formatter (same bytes as sprintf %d).
 * Everything else (G+, beta, X6/V1/D2c/D2n, Prop R's tests and their order, the F before C rule) is cert.c's code.
 * usage: cert2 worklist stride offset [nmin nmax]   (processes lines k with k % stride == offset) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef long long ll;
typedef unsigned long long ull;

static int MMAX = 0;
static int *LPF, *SPF; static unsigned char *OMG;
static void sieve(int N) {
    MMAX = N;
    LPF = calloc(N + 1, sizeof(int)); SPF = calloc(N + 1, sizeof(int)); OMG = calloc(N + 1, 1);
    for (int p = 2; p <= N; p++) if (!SPF[p]) {
        for (int q = p; q <= N; q += p) { if (!SPF[q]) SPF[q] = p; LPF[q] = p; }
        for (ll q = p; q <= N; q *= p) for (ll r = q; r <= N; r += q) OMG[r]++;
    }
}
static ll gcdl(ll a, ll b) { while (b) { ll t = a % b; a = b; b = t; } return a; }
static ll lcml(ll a, ll b) { return a / gcdl(a, b) * b; }
static ll cdivl(ll a, ll b) { return (a + b - 1) / b; }

/* ---------------- per-(n,M) data ---------------- */
static int n, M, s, nb;               /* s small values, nb big values */
static int *T1s, *sidx, *sm;          /* T1 of small value (indexed by value), index of value, sorted small values */
static int *bval, *bmu, *bev;         /* big values, class sizes, e_b */
static ll *bL; static ll *bo;         /* L_b, o matrix nb x nb */
static ll Etot;
static int *estamp, egen = 0, W2 = 0; /* edge matrix over small values (by value), stamped */
static int *sqedge;                   /* sqedge[v] = 1 if element v^2 with pieces (v,v) */
static int nG;
/* edge lists by small index */
static int *ecnt, *eoff, *elist;      /* adjacency (partner indices), all edges incident (y<z both, square once) */
static int *pcnt, *poff, *plist;      /* partners z of y as smaller piece (sorted by index), incl. square */
static int cap_small = 0, cap_big = 0, cap_el = 0;
static int *tmpY, *tmpZ; static int nE;
/* big hash */
static int *hkey, *hval, hsz = 0;
static int hget(int key, int add) {
    unsigned h = (unsigned)key * 2654435761u & (hsz - 1);
    while (hkey[h] != -1) { if (hkey[h] == key) return hval[h]; h = (h + 1) & (hsz - 1); }
    if (!add) return -1;
    hkey[h] = key; hval[h] = nb; return -2;
}
static int divs[4096];
static int least_div_above(int d, int n2, int M) { /* least divisor x of d with n2*x > M */
    int nd = 1; divs[0] = 1; int x = d;
    while (x > 1) {
        int p = SPF[x], e = 0; while (x % p == 0) { x /= p; e++; }
        int cur = nd; ll pw = 1;
        for (int k = 1; k <= e; k++) { pw *= p; for (int i = 0; i < cur; i++) divs[nd++] = divs[i] * (int)pw; }
    }
    int best = d;
    for (int i = 0; i < nd; i++) if ((ll)n2 * divs[i] > M && divs[i] < best) best = divs[i];
    return best;
}
static void build(void) {
    int r = 2 * n - 2, n2 = 2 * n;
    if (W2 < n2) {
        W2 = n2; free(estamp); estamp = calloc((size_t)W2 * W2, sizeof(int)); egen = 0;
        free(T1s); T1s = calloc(W2, sizeof(int)); free(sidx); sidx = malloc(W2 * sizeof(int));
        free(sqedge); sqedge = calloc(W2, sizeof(int));
    }
    egen++; memset(T1s, 0, n2 * sizeof(int)); memset(sqedge, 0, n2 * sizeof(int));
    int est = M / 2 + 16;
    if (cap_el < est) { cap_el = est; free(tmpY); free(tmpZ); tmpY = malloc(est * sizeof(int)); tmpZ = malloc(est * sizeof(int)); }
    int hs = 1 << 16; while (hs < 4 * (M / n2 + 64)) hs <<= 1;
    if (hsz < hs) { hsz = hs; free(hkey); free(hval); hkey = malloc(hs * sizeof(int)); hval = malloc(hs * sizeof(int));
        free(bval); free(bmu); free(bev); bval = malloc(hs * sizeof(int)); bmu = malloc(hs * sizeof(int)); bev = malloc(hs * sizeof(int)); }
    memset(hkey, -1, hsz * sizeof(int));
    nb = 0; nE = 0; nG = 0; Etot = 0;
    for (int d = M / (r + 1) + 1; d <= M; d++) {
        int P = LPF[d];
        if (P > r || OMG[d] < 3) continue;
        if (M / (d / P) >= r + 1) continue;
        nG++;
        int b = least_div_above(d, n2, M), c = d / b;
        int hard2 = ((ll)n2 * c > M);
        if (b < n2) {
            T1s[b]++;
            if (hard2) {
                if (c != b) T1s[c]++;
                int y = b < c ? b : c, z = b < c ? c : b;
                if (nE >= cap_el) { fprintf(stderr, "cert2g: edge buffer overflow at n=%d M=%d (capacity %d edges); no output for this point\n", n, M, cap_el); exit(3); } /* cert2g guard */
                tmpY[nE] = y; tmpZ[nE] = z; nE++;
            }
        } else {
            int h = hget(b, 1);
            if (h == -2) { if (2 * nb >= hsz) { fprintf(stderr, "hash full\n"); exit(2); } bval[nb] = b; bmu[nb] = 0; bev[nb] = 0; h = nb; nb++; }
            bmu[h]++;
            if (hard2) { bev[h]++; T1s[c]++; } /* c < 2n always */
        }
    }
    /* small values */
    s = 0;
    if (cap_small < n2) { cap_small = n2; free(sm); sm = malloc(n2 * sizeof(int));
        free(ecnt); free(eoff); free(pcnt); free(poff); ecnt = malloc(n2 * sizeof(int)); eoff = malloc((n2 + 1) * sizeof(int));
        pcnt = malloc(n2 * sizeof(int)); poff = malloc((n2 + 1) * sizeof(int)); }
    for (int x = 1; x < n2; x++) if (T1s[x]) { sidx[x] = s; sm[s++] = x; }
    /* sort big values ascending (insertion sort on small nb) */
    for (int i = 1; i < nb; i++) { int v = bval[i], m = bmu[i], e = bev[i], j = i - 1;
        while (j >= 0 && bval[j] > v) { bval[j + 1] = bval[j]; bmu[j + 1] = bmu[j]; bev[j + 1] = bev[j]; j--; }
        bval[j + 1] = v; bmu[j + 1] = m; bev[j + 1] = e; }
    if (cap_big < nb) { cap_big = nb + 64; free(bL); free(bo); bL = malloc(cap_big * sizeof(ll)); bo = malloc((size_t)cap_big * cap_big * sizeof(ll)); }
    for (int i = 0; i < nb; i++) { bL[i] = M / bval[i]; Etot += bev[i]; }
    for (int i = 0; i < nb; i++) { bo[(size_t)i * nb + i] = 0;
        for (int j = i + 1; j < nb; j++) { ll w = cdivl(M, lcml(bval[i], bval[j])); bo[(size_t)i * nb + j] = w; bo[(size_t)j * nb + i] = w; } }
    /* edges */
    memset(ecnt, 0, s * sizeof(int)); memset(pcnt, 0, s * sizeof(int));
    for (int k = 0; k < nE; k++) {
        int y = tmpY[k], z = tmpZ[k];
        estamp[(size_t)y * W2 + z] = egen;
        if (y == z) sqedge[y] = 1;
        int iy = sidx[y], iz = sidx[z];
        ecnt[iy]++; if (iz != iy) ecnt[iz]++; pcnt[iy]++;
    }
    eoff[0] = 0; poff[0] = 0;
    for (int i = 0; i < s; i++) { eoff[i + 1] = eoff[i] + ecnt[i]; poff[i + 1] = poff[i] + pcnt[i]; }
    static int ecap = 0;
    if (ecap < 2 * nE + 2) { ecap = 2 * nE + 2; free(elist); free(plist); elist = malloc(ecap * sizeof(int)); plist = malloc(ecap * sizeof(int)); }
    memset(ecnt, 0, s * sizeof(int)); memset(pcnt, 0, s * sizeof(int));
    for (int k = 0; k < nE; k++) {
        int iy = sidx[tmpY[k]], iz = sidx[tmpZ[k]];
        elist[eoff[iy] + ecnt[iy]++] = iz; if (iz != iy) elist[eoff[iz] + ecnt[iz]++] = iy;
        plist[poff[iy] + pcnt[iy]++] = iz;
    }
    for (int i = 0; i < s; i++) { /* sort partner lists */
        int *a = plist + poff[i], m = pcnt[i];
        for (int x = 1; x < m; x++) { int v = a[x], j = x - 1; while (j >= 0 && a[j] > v) { a[j + 1] = a[j]; j--; } a[j + 1] = v; }
    }
}
static inline int edge(int y, int z) { if (y > z) { int t = y; y = z; z = t; } return estamp[(size_t)y * W2 + z] == egen; }

/* ---------------- cert2 tables ---------------- */
#define INADM (1 << 30)
static int *CS = 0; static size_t CScap = 0; static int CSok = 0;   /* s x s, row i: CS[i*s+k] */
static int *BC = 0; static size_t BCcap = 0; static int BCok = 0;   /* s x nb: BC[k*nb+i] = ceil(M / lcm(b_i, x_k)) */
static void build_CS(void) {
    size_t need = (size_t)s * s; if (CScap < need) { CScap = need; free(CS); CS = malloc(need * sizeof(int)); }
    for (int i = 0; i < s; i++) { CS[(size_t)i * s + i] = INADM;
        for (int k = i + 1; k < s; k++) { int a = sm[i], b = sm[k]; int v;
            if (b % a == 0) v = INADM; else v = (int)cdivl(M, lcml(a, b));
            CS[(size_t)i * s + k] = v; CS[(size_t)k * s + i] = v; } }   /* symmetric; only i<k is read for (x_k | x_i) */
    CSok = 1;
}
static void build_BC(void) {
    size_t need = (size_t)nb * s + 1; if (BCcap < need) { BCcap = need; free(BC); BC = malloc(need * sizeof(int)); }
    for (int k = 0; k < s; k++) for (int i = 0; i < nb; i++) BC[(size_t)k * nb + i] = (int)cdivl(M, lcml(bval[i], sm[k]));   /* column of small value k */
    BCok = 1;
}

/* ---------------- min cut: min over R of sum_R a_i - sum_{i<j in R} o_ij ---------------- */
static ll *cap; static int capN = 0; static int *lvl, *itp, *que;
static ll dfs_flow(int u, int T, ll f, int N) {
    if (u == T) return f;
    for (; itp[u] < N; itp[u]++) { int v = itp[u]; ll c = cap[(size_t)u * N + v];
        if (c > 0 && lvl[v] == lvl[u] + 1) { ll d = dfs_flow(v, T, f < c ? f : c, N);
            if (d > 0) { cap[(size_t)u * N + v] -= d; cap[(size_t)v * N + u] += d; return d; } } }
    return 0;
}
/* a[m], o via accessor idx list into big matrix (scaled by sc) */
#define NOSTOP (-(1LL << 62))
/* Early stop: if stopat != NOSTOP, return as soon as cst + flow >= stopat. Flow only grows and max flow = min cut, so
   reaching stopat proves min >= stopat; the returned value is then a lower bound >= stopat, not the exact min. */
static ll min_quad_s(int m, const ll *a, const int *ids, ll sc, ll stopat);
static ll min_quad(int m, const ll *a, const int *ids, ll sc) { return min_quad_s(m, a, ids, sc, NOSTOP); }
static ll min_quad_s(int m, const ll *a, const int *ids, ll sc, ll stopat) {
    if (m == 0) return 0;
    int N = m + 2, S = m, T = m + 1;
    if (capN < N) { capN = N + 32; free(cap); free(lvl); free(itp); free(que);
        cap = malloc((size_t)capN * capN * sizeof(ll)); lvl = malloc(capN * sizeof(int)); itp = malloc(capN * sizeof(int)); que = malloc(capN * sizeof(int)); }
    memset(cap, 0, (size_t)N * N * sizeof(ll));
    static ll *ap = 0; static int apc = 0; if (apc < m) { apc = m + 32; free(ap); ap = malloc(apc * sizeof(ll)); }
    for (int i = 0; i < m; i++) ap[i] = a[i];
    ll cst = 0;
    for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) {
        ll w = sc * bo[(size_t)ids[i] * nb + ids[j]];
        if (w) { ap[j] -= w; cap[(size_t)j * N + i] += w; } }
    for (int i = 0; i < m; i++) { if (ap[i] >= 0) cap[(size_t)i * N + T] += ap[i]; else { cst += ap[i]; cap[(size_t)S * N + i] += -ap[i]; } }
    ll flow = 0;
    /* Greedy initial flow along the length-2 paths S -> j -> i -> T (a valid flow; Dinic then continues on the
       residual graph, so the final max flow is unchanged). */
    for (int j = 0; j < m; j++) { ll rs = cap[(size_t)S * N + j]; if (rs <= 0) continue;
        for (int i = 0; i < m && rs > 0; i++) { ll c = cap[(size_t)j * N + i]; if (c <= 0) continue;
            ll rt = cap[(size_t)i * N + T]; if (rt <= 0) continue;
            ll d = rs < c ? rs : c; if (rt < d) d = rt;
            cap[(size_t)S * N + j] -= d; cap[(size_t)j * N + S] += d;
            cap[(size_t)j * N + i] -= d; cap[(size_t)i * N + j] += d;
            cap[(size_t)i * N + T] -= d; cap[(size_t)T * N + i] += d;
            rs -= d; flow += d; } }
    if (stopat != NOSTOP && cst + flow >= stopat) return cst + flow;
    for (;;) {
        for (int i = 0; i < N; i++) lvl[i] = -1;
        int qh = 0, qt = 0; que[qt++] = S; lvl[S] = 0;
        while (qh < qt) { int u = que[qh++]; for (int v = 0; v < N; v++) if (lvl[v] < 0 && cap[(size_t)u * N + v] > 0) { lvl[v] = lvl[u] + 1; que[qt++] = v; } }
        if (lvl[T] < 0) break;
        for (int i = 0; i < N; i++) itp[i] = 0;
        ll f; while ((f = dfs_flow(S, T, (ll)4e18, N)) > 0) { flow += f; if (stopat != NOSTOP && cst + flow >= stopat) return cst + flow; }
    }
    return cst + flow;
}

/* ---------------- the R-test ---------------- */
static ll phi[3][3]; static int phiok[3][3];   /* [theta: 0,1/2,1][t], scaled by 2 */
static int *allids; static ll *abuf; static int *pids;
static ll get_phi(int th, int t) {
    if (!phiok[th][t]) {
        for (int i = 0; i < nb; i++) abuf[i] = 2 * (bL[i] - t - bev[i]) - (ll)th * bmu[i];
        phi[th][t] = min_quad(nb, abuf, allids, 2); phiok[th][t] = 1;
    }
    return phi[th][t];
}
static unsigned long long nQpass = 0, nExact = 0;   /* statistics (stderr with CERT2_STATS=1) */
static ll *ellb, *Orow, *boRow; static int *qids; static ll *Ecache; static int Ecap = 0;
static ll Eval(int w) {   /* E(w) = sum over big classes of (ceil(M/lcm(b, w)) - 1), memoised per small value */
    int i = sidx[w];
    if (Ecache[i] < 0) { ll e = 0; for (int b = 0; b < nb; b++) e += cdivl(M, lcml(bval[b], w)) - 1; Ecache[i] = e; }
    return Ecache[i];
}
/* returns 'S','F','C','X' */
static char rtest(int nW, const int *Wv, ll UW, ll TV, ll E2V) {
    const ll nD = n + MUT; ll E2p = E2V < nD ? E2V : nD;
    if (UW >= nD + E2p + Etot) return 'S';
    if (nW <= 2) {
        ll Ew = 0;
        for (int k = 0; k < nW; k++) Ew += Eval(Wv[k]);
        for (int th = 0; th <= 2; th++) { /* theta = th/2; everything scaled by 2 */
            ll val = get_phi(th, nW) - 2 * Ew + 2 * UW - (ll)th * TV - (ll)(2 - th) * nD - 2 * E2p;
            if (val >= 0) return 'F';
        }
    }
    int np = 0; ll mumQ = 0, eQ = 0;
    if (nb > 0 && !BCok) build_BC();
    int wix[4096]; for (int k = 0; k < nW; k++) wix[k] = sidx[Wv[k]];
    for (int i = 0; i < nb; i++) ellb[i] = bL[i];
    for (int k = 0; k < nW; k++) { const int *col = BC + (size_t)wix[k] * nb;
        for (int i = 0; i < nb; i++) ellb[i] -= col[i]; }          /* ellb[i] = L_i - sum_w cdivl(M, lcml(bval[i], w)) */
    for (int i = 0; i < nb; i++) {
        ll l = ellb[i];
        if (l >= 1) pids[np++] = i; else { mumQ += bmu[i]; eQ += bev[i]; }
    }
    ll OP = 0;   /* Orow[x] = sum_{y in P, y != x} o_xy (for Lemma Q); OP = sum_x Orow[x], as in cert.c */
    if (2 * np >= nb) {   /* few classes outside P: subtract them from the full row sums (o_ii = 0) */
        int nq = 0; for (int i = 0; i < nb; i++) if (ellb[i] < 1) qids[nq++] = i;
        for (int x = 0; x < np; x++) { const ll *orow = bo + (size_t)pids[x] * nb; ll ox = boRow[pids[x]];
            for (int y = 0; y < nq; y++) ox -= orow[qids[y]];
            Orow[x] = ox; OP += ox; }
    } else
    for (int x = 0; x < np; x++) { ll ox = 0; const ll *orow = bo + (size_t)pids[x] * nb;
        for (int y = 0; y < np; y++) if (x != y) ox += orow[pids[y]];
        Orow[x] = ox; OP += ox; }
    ll need = nD + E2p + Etot - UW;
    ll lo = 1, hi = need + OP + 1; if (hi < 1) hi = 1;
    while (lo < hi) { ll mid = (lo + hi) / 2; if (mid * mid >= need * (mid + OP)) hi = mid; else lo = mid + 1; }
    ll Xs = lo;
    /* The 25 (theta, eta) trials are tried in an adaptive order: the pair that succeeded last time first, then the
       rest in the original order. Any success returns 'C', so the result does not depend on the order. */
    /* cert2: pass 0 tries Lemma Q's lower bound for each trial (no max flow); pass 1 is cert.c's exact test.  A trial
       that passes in pass 0 passes the exact test too (Lemma Q), so the result ('C' iff some trial passes exactly)
       is the same as cert.c's. */
    static int last_th = 1, last_ek = 0;
    static const int etn[5] = {0, 1, 2, 4, 8}; /* eta = etn/8 */
    for (int pass = 0; pass < 2; pass++)
    for (int tr = -1; tr < 25; tr++) {
        int th, ek;
        if (tr < 0) { th = last_th; ek = last_ek; } else { th = tr / 5; ek = tr % 5; if (th == last_th && ek == last_ek) continue; }
        {   /* theta = th/4 */
            int et = etn[ek];                     /* scale 32: (1+eta) l *32 = (8+et)*4*l ; theta mu *32 = 8 th mu */
            for (int x = 0; x < np; x++) { int i = pids[x]; abuf[x] = (ll)(8 + et) * 4 * ellb[i] - 8LL * th * bmu[i] - 32LL * bev[i]; }
            ll cst = 32 * UW - 8LL * th * TV - 8LL * (4 - th) * nD - 32 * E2p - 8LL * th * mumQ - 32 * eQ - 4LL * et * (Xs - 1);
            if (pass == 0) {   /* Lemma Q: min_R [sum_R a - 32 sum_{i<j in R} o] >= (1/2) sum_x min(0, 2 a_x - 32 Orow[x]) */
                ll q = 2 * cst; for (int x = 0; x < np; x++) { ll t = 2 * abuf[x] - 32 * Orow[x]; if (t < 0) q += t; }
                if (q >= 0) { last_th = th; last_ek = ek; nQpass++; return 'C'; }
            } else { nExact++; if (min_quad_s(np, abuf, pids, 32, -cst) + cst >= 0) { last_th = th; last_ek = ek; return 'C'; } }
        }
    }
    return 'X';
}

/* ---------------- log ---------------- */
static ull loghash = 0; static ull nlog = 0, nlogD2n = 0;
static char linebuf[1 << 16];
static char istr[4096][6]; static unsigned char ilen[4096]; static int istr_ok = 0;   /* decimal strings of 0..4095 */
static inline int putint_slow(char *b, int v);
static inline int putint(char *b, int v) {   /* same bytes as sprintf("%d", v) */
    if (v >= 0 && v < 4096) {
        if (!istr_ok) { for (int i = 0; i < 4096; i++) ilen[i] = (unsigned char)putint_slow(istr[i], i); istr_ok = 1; }
        memcpy(b, istr[v], 6); return ilen[v];   /* 6 bytes copied, ilen[v] <= 4 used; linebuf has room */
    }
    return putint_slow(b, v);
}
static inline int putint_slow(char *b, int v) {
    char t[16]; int k = 0, p = 0; unsigned u = v < 0 ? (b[p++] = '-', 0u - (unsigned)v) : (unsigned)v;
    do { t[k++] = (char)('0' + u % 10); u /= 10; } while (u);
    while (k) b[p++] = t[--k];
    return p;
}
static void addlog(const char *kind, int nW, const int *W, int nV, const int *V, char r) {
    int p = 0; for (const char *c = kind; *c; c++) linebuf[p++] = *c; linebuf[p++] = ':';
    for (int k = 0; k < nW; k++) { if (k) linebuf[p++] = ','; p += putint(linebuf + p, W[k]); }
    linebuf[p++] = ':';
    static int tmp[4096]; for (int k = 0; k < nV; k++) tmp[k] = V[k];
    for (int a = 1; a < nV; a++) { int v = tmp[a], j = a - 1; while (j >= 0 && tmp[j] > v) { tmp[j + 1] = tmp[j]; j--; } tmp[j + 1] = v; }
    for (int k = 0; k < nV; k++) { if (k) linebuf[p++] = ','; p += putint(linebuf + p, tmp[k]); }
    linebuf[p++] = ':'; linebuf[p++] = r; linebuf[p] = 0;
    ull h = 0xcbf29ce484222325ULL;
    for (const char *c = linebuf; *c; c++) { h ^= (unsigned char)*c; h *= 0x100000001b3ULL; }
    loghash += h; nlog++;
}
static int cmpstr(const void *a, const void *b) { return strcmp(*(char *const *)a, *(char *const *)b); }
static ull cntS, cntF, cntC, cntX, nodes;
static char failbuf[4096]; static int nfail;
static void record(const char *kind, int nW, const int *W, int nV, const int *V, char r) {
    if (r == 'S') { cntS++; return; }
    if (r == 'F') cntF++; else if (r == 'C') cntC++; else cntX++;
    addlog(kind, nW, W, nV, V, r);
    if (r == 'X' && nfail < 5) { nfail++; size_t l = strlen(failbuf); snprintf(failbuf + l, sizeof failbuf - l, " %.900s", linebuf); }
}

/* ---------------- B&B over antichains (CNT) ---------------- */
static int rM;
static int *inV, *Wst, *Vst, nWst, nVst; static int *suf;
static ll Fbound(int start) {
    ll f = suf[start];
    for (int k = 0; k < nVst; k++) { int y = Vst[k]; if (sm[y] > rM) continue;
        int *a = plist + poff[y], m = pcnt[y]; int lo = 0, hi = m; /* first >= start */
        while (lo < hi) { int mid = (lo + hi) / 2; if (a[mid] >= start) hi = mid; else lo = mid + 1; }
        f += m - lo; }
    return f;
}
static int Wvals[4096], Vvals[4096];   /* small values p < 2n, so sizes < 2n <= 4096 (guarded in main) */
/* cert2: acc[d][k] = sum_{w in W} CS[w][k] (INADM if some w | x_k) at the node of depth d = |W|, valid for k >= start;
   Dp[j] = sum over present multiples u of x_j (u < 2n) of ecnt[u] + [x_u <= rM] pcnt[u]   (note, Lemma S2). */
static int **acc = 0; static int accdepth = 0, accs = 0; static ll *Dp = 0; static int Dpcap = 0;
static ull nskip = 0;
static void dfs(ll LB, ll e2, ll tV, int start) {
    nodes++;
    if (nWst > 0 && nVst >= 3) {
        for (int k = 0; k < nWst; k++) Wvals[k] = sm[Wst[k]];
        char r = rtest(nWst, Wvals, LB, tV, e2);
        for (int k = 0; k < nVst; k++) Vvals[k] = sm[Vst[k]];
        record("CNT", nWst, Wvals, nVst, Vvals, r);
    }
    ll FB = Fbound(start);
    ll cap2 = e2 + FB; if (cap2 > n) cap2 = n;
    if (LB >= n + cap2 + Etot) return;
    int d = nWst;
    if (d >= accdepth) { int nd = d + 8; acc = realloc(acc, nd * sizeof(int *));
        for (int i = accdepth; i < nd; i++) acc[i] = malloc((size_t)accs * sizeof(int)); accdepth = nd; }
    if ((ll)M * (d + 1) >= INADM) { fprintf(stderr, "acc overflow guard\n"); exit(3); }   /* sums of d terms <= M stay < INADM */
    int *ac = acc[d];
    if (d == 0) { for (int k = start; k < s; k++) ac[k] = 0; }
    else { const int *ap = acc[d - 1], *row = CS + (size_t)Wst[d - 1] * s;
        for (int k = start; k < s; k++) { int u = ap[k], c = row[k]; ac[k] = ((u | c) >= INADM) ? INADM : u + c; } }
    ll PV = FB - suf[start];          /* sum over y in V, x_y <= rM, of #{partners of index >= start} */
    ll base = n + Etot, e2PV = e2 + PV;
    for (int j = start; j < s; j++) {
        if (ac[j] >= INADM) continue;    /* some w in W divides x_j (cert.c: x % w == 0) */
        int x = sm[j];
        ll add = M / x - ac[j];          /* = M/x - sum_w ceil(M/lcm(x, w)) */
        if (add < 0) add = 0;
        {   /* Lemma S2: child j is a pruned (all-S) leaf in cert.c; count it as cert.c does and skip it */
            ll bnd = e2PV + suf[j + 1] + Dp[j]; if (bnd > n) bnd = n;
            if (LB + add >= base + bnd) {
                nodes++; nskip++;
                if (nVst >= 3) cntS++;
                else { int nv = nVst; for (int y = x; y < 2 * n; y += x) if (T1s[y] && !inV[sidx[y]]) nv++;
                       if (nv >= 3) cntS++; }
                continue;
            }
        }
        int v0 = nVst; ll de = 0, dt = 0;
        for (ll y = x; y < 2 * n; y += x) {
            if (!T1s[y]) continue; int u = sidx[y]; if (inV[u]) continue;
            inV[u] = 1; Vst[nVst++] = u; dt += T1s[y];
            for (int q = eoff[u]; q < eoff[u + 1]; q++) { int z = elist[q];
                if (z == u) de++;                     /* square: listed once */
                else if (inV[z]) { de++; dt--; } }
        }
        Wst[nWst++] = j;
        dfs(LB + add, e2 + de, tV + dt, j + 1);
        nWst--;
        while (nVst > v0) inV[Vst[--nVst]] = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: cert2 worklist stride offset [nmin nmax]\n"); return 1; }
    int stride = atoi(argv[2]), off = atoi(argv[3]);
    int stats = getenv("CERT2_STATS") && atoi(getenv("CERT2_STATS"));
    int nmin = argc > 5 ? atoi(argv[4]) : 0, nmax = argc > 5 ? atoi(argv[5]) : 1 << 30;
    FILE *f = fopen(argv[1], "r"); if (!f) { perror("worklist"); return 1; }
    sieve(1300000);
    int nn, MM, mask; long k = -1;
    while (fscanf(f, "%d %d %d", &nn, &MM, &mask) == 3) {
        k++; if (k % stride != off) continue;
        if (nn < nmin || nn > nmax) continue;
        struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
        n = nn; M = MM; if (M > MMAX) { fprintf(stderr, "M too large\n"); return 1; }
        if (2 * n > 4096) { fprintf(stderr, "n too large for fixed buffers\n"); return 1; }
        build();
        free(allids); free(abuf); free(pids); free(ellb); free(Orow);
        allids = malloc((nb + 1) * sizeof(int)); abuf = malloc((nb + 1) * sizeof(ll)); pids = malloc((nb + 1) * sizeof(int)); ellb = malloc((nb + 1) * sizeof(ll));
        Orow = malloc((nb + 1) * sizeof(ll)); BCok = 0; CSok = 0;
        free(boRow); free(qids); boRow = malloc((nb + 1) * sizeof(ll)); qids = malloc((nb + 1) * sizeof(int));
        for (int i = 0; i < nb; i++) { ll t = 0; for (int j = 0; j < nb; j++) t += bo[(size_t)i * nb + j]; boRow[i] = t; }
        for (int i = 0; i < nb; i++) allids[i] = i;
        if (Ecap < s + 1) { Ecap = s + 64; free(Ecache); Ecache = malloc(Ecap * sizeof(ll)); }
        for (int i = 0; i < s; i++) Ecache[i] = -1;
        memset(phiok, 0, sizeof phiok);
        cntS = cntF = cntC = cntX = nodes = 0; nfail = 0; failbuf[0] = 0;
        loghash = 0; nlog = 0; nlogD2n = 0;
        int W[2], V[2];
        if (mask & 1) record("X6", 0, W, 0, V, rtest(0, W, 0, 0, 0));
        for (int i = 0; i < s; i++) { int v = sm[i];
            if (((mask & 2) && (ll)v * v > M) || ((mask & 4) && (ll)v * v <= M)) {
                W[0] = v; V[0] = v; record("V1", 1, W, 1, V, rtest(1, W, M / v, T1s[v], sqedge[v])); } }
        if (mask & 8) for (int i = 0; i < s; i++) { int v = sm[i];
            for (int w = 2 * v; w < 2 * n; w += v) if (T1s[w]) {
                ll TV = T1s[v] + T1s[w] - edge(v, w), E2V = sqedge[v] + sqedge[w] + edge(v, w);
                W[0] = v; V[0] = v; V[1] = w; record("D2c", 1, W, 2, V, rtest(1, W, M / v, TV, E2V)); } }
        if (mask & 16) {
            ll K = n + 3 + Etot;             /* E2({v,w}) <= 3 */
            ull tot = (ull)s * (s - 1) / 2, divp = 0, checked = 0;
            for (int i = 0; i < s; i++) for (int w = 2 * sm[i]; w < 2 * n; w += sm[i]) if (T1s[w]) divp++;
            for (int j = s - 1; j >= 0; j--) {
                ll w = sm[j];
                if (w * (K + 3) <= 2LL * M) break;              /* Lemma P(a): U > 2M/w - 3 >= K */
                for (int i = j - 1; i >= 0; i--) {
                    ll v = sm[i];
                    if (!(2LL * M * w + M * v < 2 * v * w * (K + 3))) break;   /* Lemma P(b), monotone in v */
                    if (w % v == 0) continue;
                    checked++;
                    ll add = M / w - cdivl(M, lcml(v, w)); if (add < 0) add = 0;
                    ll UW = M / v + add;
                    if (UW >= K) continue;   /* counted as S below */
                    ll TV = T1s[v] + T1s[w] - edge(v, w), E2V = sqedge[v] + sqedge[w] + edge(v, w);
                    W[0] = v; W[1] = w; V[0] = v; V[1] = w;
                    char r = rtest(2, W, UW, TV, E2V);
                    if (r == 'S') continue;
                    record("D2n", 2, W, 2, V, r); nlogD2n++;
                }
            }
            (void)checked;
            cntS += tot - divp;           /* all antichain pairs; non-S ones are subtracted next */
            /* subtract the non-S ones recorded with kind D2n */
            cntS -= nlogD2n;
        }
        if (mask & 32) {
            rM = 0; while ((ll)(rM + 1) * (rM + 1) <= M) rM++;
            static int capB = 0;
            if (capB < s + 1) { capB = s + 64; free(inV); free(Wst); free(Vst); free(suf);
                inV = calloc(capB, sizeof(int)); Wst = malloc(capB * sizeof(int)); Vst = malloc(capB * sizeof(int)); suf = malloc((capB + 1) * sizeof(int)); }
            memset(inV, 0, capB * sizeof(int)); nWst = nVst = 0;
            suf[s] = 0; for (int i = s - 1; i >= 0; i--) suf[i] = suf[i + 1] + (sm[i] <= rM ? pcnt[i] : 0);
            build_CS();
            if (accs < s) { for (int i = 0; i < accdepth; i++) { free(acc[i]); acc[i] = malloc((size_t)(s + 64) * sizeof(int)); } accs = s + 64; }
            if (Dpcap < s) { Dpcap = s + 64; free(Dp); Dp = malloc(Dpcap * sizeof(ll)); }
            for (int j = 0; j < s; j++) { ll t = 0;
                for (int y = sm[j]; y < 2 * n; y += sm[j]) if (T1s[y]) { int u = sidx[y]; t += ecnt[u] + (y <= rM ? pcnt[u] : 0); }
                Dp[j] = t; }
            dfs(0, 0, 0, 0);
        }
        ull h = loghash;
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double sec = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        printf("%d\t%d\t%d\tG=%d small=%d big=%d Etot=%lld S=%llu F=%llu C=%llu X=%llu nodes=%llu hash=%016llx\t%.4f%s%s\n",
               n, M, mask, nG, s, nb, Etot, cntS, cntF, cntC, cntX, nodes, h, sec, nfail ? "\tFAILS=" : "", failbuf);
        fflush(stdout);
        if (stats) { fprintf(stderr, "%d\t%d\tskipped_leaves=%llu Q_pass=%llu exact_cut_trials=%llu\n", n, M, nskip, nQpass, nExact);
            nskip = nQpass = nExact = 0; }
    }
    return 0;
}
