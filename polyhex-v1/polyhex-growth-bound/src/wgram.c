/* wgram.c -- fast builder / evaluator / exact checker for the generalised DFS window
 * grammar of polyhexes (window W, non-root order, root order).  Same rules as
 * gram_ref.py (which reproduces dfs_state.py exactly for W = B_2, default order).
 *
 * Build:   gcc -O2 -fopenmp -shared -fPIC -o libwgram.so wgram.c        (library, ctypes)
 *          gcc -O2 -fopenmp -DWGRAM_MAIN -o wgram wgram.c                (checker CLI)
 *
 * Spec file (text):  n  then n lines "q s"  then "order o0..o5"  then "rootorder r0..r5".
 *
 * System (factored):
 *   Y[t,o]           = x * sum_{C subseq of free(t)} ( [C empty][(Sv & X_t) == o]  +  Q[(X_t, Sv|C, C), o] )
 *   Q[(X,s,k1..kL),f] = sum_{o in outs(ct)} Y[ct,o] * ( L==1 ? [((s|back(o)) & X) == f] : Q[(X, s|back(o), k2..kL), f] )
 *   with ct = type of child k1 (entry (s moved to child frame) ∩ W, exit region X_{k1}).
 *   Chain states keep only the bits of s that can still matter (cells the remaining
 *   children can see, and the exit region X); this merges chain states and does not
 *   change the expanded Y-only system.  Q equations carry no x and the dependencies
 *   among Q are acyclic (L strictly decreases); this is re-checked in the checker.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef uint64_t u64;
typedef unsigned __int128 u128;

static const int DQ[6] = {1, 1, 0, -1, -1, 0}, DS[6] = {0, -1, -1, 0, 1, 1};
static int NC, CQ[64], CS[64];
static int ORD[6], RORD[6];
static u64 TR[6][8][256], BK[6][8][256], DOM[6], XM[6], DBIT[6], ZBIT;
static int NXL; static u64 XL[8]; static int SLOTX[6];   /* XL[0] = 0: root */
static int VERB = 1;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void die(const char *m) { fprintf(stderr, "wgram: %s\n", m); exit(1); }
static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) die("out of memory"); return p; }
static void *xrealloc(void *p, size_t n) { p = realloc(p, n ? n : 1); if (!p) die("out of memory"); return p; }

static void rot1(int *q, int *s) { int a = *q + *s, b = -*q; *q = a; *s = b; }
static void rotk(int *q, int *s, int k) { k = ((k % 6) + 6) % 6; while (k--) rot1(q, s); }
static int cellidx(int q, int s) { for (int i = 0; i < NC; i++) if (CQ[i] == q && CS[i] == s) return i; return -1; }
static inline u64 apply(u64 T[8][256], u64 m) {
    u64 r = 0; for (int b = 0; b < 8 && m; b++, m >>= 8) r |= T[b][m & 255]; return r;
}

/* ---------------- generic hash map: key (a,b,c) -> int ---------------- */
typedef struct { u64 *a, *b; uint32_t *c; int32_t *v; size_t cap, n; } HMap;
static void hm_init(HMap *h, size_t cap) {
    size_t c = 1024; while (c < 2 * cap) c <<= 1;
    h->cap = c; h->n = 0;
    h->a = xmalloc(c * 8); h->b = xmalloc(c * 8); h->c = xmalloc(c * 4); h->v = xmalloc(c * 4);
    memset(h->v, 0xff, c * 4);
}
static void hm_free(HMap *h) { free(h->a); free(h->b); free(h->c); free(h->v); memset(h, 0, sizeof *h); }
static inline u64 hmix(u64 a, u64 b, uint32_t c) {
    u64 x = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL ^ (u64)c * 0x165667B19E3779F9ULL;
    x ^= x >> 31; x *= 0xD6E8FEB86659FD93ULL; x ^= x >> 32; return x;
}
static int32_t hm_get(HMap *h, u64 a, u64 b, uint32_t c) {
    size_t m = h->cap - 1, i = hmix(a, b, c) & m;
    while (h->v[i] >= 0) { if (h->a[i] == a && h->b[i] == b && h->c[i] == c) return h->v[i]; i = (i + 1) & m; }
    return -1;
}
static void hm_grow(HMap *h);
static void hm_put(HMap *h, u64 a, u64 b, uint32_t c, int32_t v) {
    if (2 * (h->n + 1) > h->cap) hm_grow(h);
    size_t m = h->cap - 1, i = hmix(a, b, c) & m;
    while (h->v[i] >= 0) { if (h->a[i] == a && h->b[i] == b && h->c[i] == c) { h->v[i] = v; return; } i = (i + 1) & m; }
    h->a[i] = a; h->b[i] = b; h->c[i] = c; h->v[i] = v; h->n++;
}
static void hm_grow(HMap *h) {
    HMap g; hm_init(&g, h->cap);
    for (size_t i = 0; i < h->cap; i++) if (h->v[i] >= 0) hm_put(&g, h->a[i], h->b[i], h->c[i], h->v[i]);
    hm_free(h); *h = g;
}

/* ---------------- spec ---------------- */
int wg_load_spec(const char *fn) {
    FILE *f = fopen(fn, "r"); if (!f) die("cannot open spec");
    if (fscanf(f, "%d", &NC) != 1 || NC < 7 || NC > 64) die("bad cell count");
    for (int i = 0; i < NC; i++) if (fscanf(f, "%d %d", &CQ[i], &CS[i]) != 2) die("bad cell");
    char w[64];
    if (fscanf(f, "%63s", w) != 1 || strcmp(w, "order")) die("expected order");
    for (int i = 0; i < 6; i++) if (fscanf(f, "%d", &ORD[i]) != 1) die("bad order");
    if (fscanf(f, "%63s", w) != 1 || strcmp(w, "rootorder")) die("expected rootorder");
    for (int i = 0; i < 6; i++) if (fscanf(f, "%d", &RORD[i]) != 1) die("bad rootorder");
    fclose(f);
    for (int i = 0; i < NC; i++) for (int j = 0; j < i; j++) if (CQ[i] == CQ[j] && CS[i] == CS[j]) die("duplicate cell");
    int seen = 0, rseen = 0;
    for (int i = 0; i < 6; i++) { if (ORD[i] < 0 || ORD[i] > 5 || RORD[i] < 0 || RORD[i] > 5) die("order entry"); seen |= 1 << ORD[i]; rseen |= 1 << RORD[i]; }
    if (seen != 63 || rseen != 63) die("order not a permutation");
    int z = cellidx(0, 0); if (z < 0) die("W must contain 0");
    ZBIT = 1ULL << z;
    for (int k = 0; k < 6; k++) { int d = cellidx(DQ[k], DS[k]); if (d < 0) die("W must contain N(0)"); DBIT[k] = 1ULL << d; }
    /* tables: child frame of slot k: u -> rho^{-k}(u - d_k) */
    memset(TR, 0, sizeof TR); memset(BK, 0, sizeof BK);
    for (int k = 0; k < 6; k++) {
        u64 trc[64], bkc[64]; DOM[k] = 0; XM[k] = 0;
        for (int i = 0; i < NC; i++) {
            int q = CQ[i] - DQ[k], s = CS[i] - DS[k]; rotk(&q, &s, -k);
            int j = cellidx(q, s); trc[i] = j >= 0 ? 1ULL << j : 0;
            if (j >= 0) { DOM[k] |= 1ULL << i; XM[k] |= 1ULL << j; }
            q = CQ[i]; s = CS[i]; rotk(&q, &s, k); q += DQ[k]; s += DS[k];
            j = cellidx(q, s); bkc[i] = j >= 0 ? 1ULL << j : 0;
        }
        for (int b = 0; b < 8; b++) for (int v = 0; v < 256; v++) {
            u64 r1 = 0, r2 = 0;
            for (int t = 0; t < 8; t++) if (v >> t & 1) { int i = 8 * b + t; if (i < NC) { r1 |= trc[i]; r2 |= bkc[i]; } }
            TR[k][b][v] = r1; BK[k][b][v] = r2;
        }
    }
    NXL = 1; XL[0] = 0;
    for (int k = 0; k < 6; k++) {
        int f = -1; for (int j = 1; j < NXL; j++) if (XL[j] == XM[k]) f = j;
        if (f < 0) { f = NXL; XL[NXL++] = XM[k]; }
        SLOTX[k] = f;
    }
    return NC;
}

/* ---------------- types and exit states ---------------- */
static int MEMO_ONLY = 0;   /* when set, closure is final: no new types / chain states */
static int NT, TCAP; static u64 *TS; static int *TXI;   /* type: (S, xi); xi==0 root */
static HMap TMAP;
static u64 **OUTS; static int *NOUT, *COUT;           /* per type list of exit masks */
static HMap OMAP;                                        /* (o, type) -> 1 */

static int gettype(u64 S, int xi) {
    int32_t v = hm_get(&TMAP, S, 0, xi);
    if (v >= 0) return v;
    if (MEMO_ONLY) die("new type in equation phase");
    if (NT == TCAP) {
        TCAP = TCAP ? 2 * TCAP : 1024;
        TS = xrealloc(TS, TCAP * 8); TXI = xrealloc(TXI, TCAP * 4);
        OUTS = xrealloc(OUTS, TCAP * sizeof(u64 *)); NOUT = xrealloc(NOUT, TCAP * 4); COUT = xrealloc(COUT, TCAP * 4);
    }
    TS[NT] = S; TXI[NT] = xi; OUTS[NT] = NULL; NOUT[NT] = 0; COUT[NT] = 0;
    hm_put(&TMAP, S, 0, xi, NT);
    return NT++;
}
static int addout(int t, u64 o) {
    if (hm_get(&OMAP, o, 0, t) >= 0) return 0;
    hm_put(&OMAP, o, 0, t, 1);
    if (NOUT[t] == COUT[t]) { COUT[t] = COUT[t] ? 2 * COUT[t] : 4; OUTS[t] = xrealloc(OUTS[t], COUT[t] * 8); }
    OUTS[t][NOUT[t]++] = o;
    return 1;
}
static int cmpu64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }

/* free slots of a type, in its order */
static int freeslots(int t, int *sl) {
    const int *ord = TXI[t] == 0 ? RORD : ORD; int n = 0;
    for (int i = 0; i < 6; i++) if (!(TS[t] & DBIT[ord[i]])) sl[n++] = ord[i];
    if (TXI[t] != 0) for (int i = 0; i < n; i++) if (sl[i] == 2 || sl[i] == 3 || sl[i] == 4) die("d2/d3/d4 free at a non-root type");
    return n;
}
static inline u64 relevant(const int *kids, int L, int xi) {
    u64 r = XL[xi]; for (int i = 0; i < L; i++) r |= DOM[kids[i]]; return r;
}
static inline uint32_t kcode(const int *kids, int L, int xi) {
    uint32_t c = 0; for (int i = 0; i < L; i++) c |= (uint32_t)(kids[i] + 1) << (3 * i);
    return c | (uint32_t)xi << 20 | (uint32_t)L << 24;
}

/* ---------------- chain memo: (sig, kcode) -> fin list ---------------- */
static HMap CMAP; static int NCH, CHCAP;
static int64_t *CHOFF; static int *CHLEN; static u64 *CHSIG; static uint32_t *CHCODE;
static u64 *FPOOL; static int64_t FPN, FPCAP;

static int reach(u64 sig, const int *kids, int L, int xi) {
    sig &= relevant(kids, L, xi);
    uint32_t code = kcode(kids, L, xi);
    int32_t id = hm_get(&CMAP, sig, 0, code);
    if (id >= 0) return id;
    if (MEMO_ONLY) die("chain state missing from final memo");
    u64 buf_static[64]; u64 *buf = buf_static; int nb = 0, cb = 64;
    if (L == 0) { buf[nb++] = sig & XL[xi]; }
    else {
        int k = kids[0];
        int ct = gettype(apply(TR[k], sig), SLOTX[k]);
        int no = NOUT[ct];
        for (int i = 0; i < no; i++) {
            u64 s2 = sig | apply(BK[k], OUTS[ct][i]);
            int sub = reach(s2, kids + 1, L - 1, xi);
            for (int j = 0; j < CHLEN[sub]; j++) {
                if (nb == cb) { cb *= 2; if (buf == buf_static) { buf = xmalloc(cb * 8); memcpy(buf, buf_static, 64 * 8); } else buf = xrealloc(buf, cb * 8); }
                buf[nb++] = FPOOL[CHOFF[sub] + j];
            }
        }
        qsort(buf, nb, 8, cmpu64);
        int m = 0; for (int i = 0; i < nb; i++) if (m == 0 || buf[i] != buf[m - 1]) buf[m++] = buf[i];
        nb = m;
    }
    if (NCH == CHCAP) {
        CHCAP = CHCAP ? 2 * CHCAP : 1 << 16;
        CHOFF = xrealloc(CHOFF, CHCAP * 8); CHLEN = xrealloc(CHLEN, CHCAP * 4); CHSIG = xrealloc(CHSIG, CHCAP * 8); CHCODE = xrealloc(CHCODE, CHCAP * 4);
    }
    if (FPN + nb > FPCAP) { while (FPN + nb > FPCAP) FPCAP = FPCAP ? 2 * FPCAP : 1 << 20; FPOOL = xrealloc(FPOOL, FPCAP * 8); }
    memcpy(FPOOL + FPN, buf, nb * 8);
    if (buf != buf_static) free(buf);
    id = NCH++;
    CHOFF[id] = FPN; CHLEN[id] = nb; CHSIG[id] = sig; CHCODE[id] = code; FPN += nb;
    hm_put(&CMAP, sig, 0, code, id);
    return id;
}
static void memo_reset(void) {
    if (CMAP.cap) hm_free(&CMAP);
    hm_init(&CMAP, 1 << 16); NCH = 0; FPN = 0;
}

static int ROUNDS;
int wg_closure(void) {
    double t0 = now();
    if (TMAP.cap) die("closure called twice");
    hm_init(&TMAP, 1 << 12); hm_init(&OMAP, 1 << 14);
    gettype(ZBIT, 0);
    ROUNDS = 0;
    for (;;) {
        memo_reset(); int changed = 0; ROUNDS++;
        for (int t = 0; t < NT; t++) {
            int sl[6]; int n = freeslots(t, sl);
            u64 Sv = TS[t]; for (int i = 0; i < n; i++) Sv |= DBIT[sl[i]];
            int xi = TXI[t];
            for (int m = 0; m < (1 << n); m++) {
                int C[6], L = 0; for (int i = 0; i < n; i++) if (m >> i & 1) C[L++] = sl[i];
                int id = reach(Sv, C, L, xi);
                for (int j = 0; j < CHLEN[id]; j++) changed |= addout(t, FPOOL[CHOFF[id] + j]);
            }
        }
        long nv = 0; for (int t = 0; t < NT; t++) nv += NOUT[t];
        if (VERB) fprintf(stderr, " round %d: types %d, Y-vars %ld, chain states %d (%.1fs)\n", ROUNDS, NT, nv, NCH, now() - t0);
        if (!changed) break;
    }
    for (int t = 0; t < NT; t++) qsort(OUTS[t], NOUT[t], 8, cmpu64);
    return NT;
}

/* ---------------- equations ---------------- */
static int NY; static int *YBASE;            /* Y var of (t, i-th sorted out) = YBASE[t]+i */
static int64_t NQ; static int *CHQ;          /* chain id -> first Q var (block of CHLEN), or -1 */
static int *QLEVEL;
/* Q terms */
static int64_t *QST; static int *QTY, *QTQ; static int64_t NQT, QTCAP;
/* Y terms: list of Q vars (or -1 for the constant 1) */
static int64_t *YST; static int *YTQ; static int64_t NYT;
static int ROOTVAR;

static int yvar(int t, u64 o) {
    u64 *a = OUTS[t]; int lo = 0, hi = NOUT[t] - 1;
    while (lo <= hi) { int mid = (lo + hi) / 2; if (a[mid] == o) return YBASE[t] + mid; if (a[mid] < o) lo = mid + 1; else hi = mid - 1; }
    die("exit state not in closure");
    return -1;
}
static int finpos(int ch, u64 f) {
    u64 *a = FPOOL + CHOFF[ch]; int lo = 0, hi = CHLEN[ch] - 1;
    while (lo <= hi) { int mid = (lo + hi) / 2; if (a[mid] == f) return mid; if (a[mid] < f) lo = mid + 1; else hi = mid - 1; }
    return -1;
}
/* temporary per-Q term lists, built in post-order */
typedef struct { int64_t qid; } dummy_t;
static int64_t *QTMP_ST; static int *QTMP_Y, *QTMP_Q; static int64_t QTMP_N, QTMP_CAP;
static void qt_push(int y, int q) {
    if (QTMP_N == QTMP_CAP) { QTMP_CAP = QTMP_CAP ? 2 * QTMP_CAP : 1 << 20; QTMP_Y = xrealloc(QTMP_Y, QTMP_CAP * 4); QTMP_Q = xrealloc(QTMP_Q, QTMP_CAP * 4); }
    QTMP_Y[QTMP_N] = y; QTMP_Q[QTMP_N] = q; QTMP_N++;
}
static int64_t QSTCAP;
static int mkchain(u64 sig, const int *kids, int L, int xi) {
    int ch = reach(sig, kids, L, xi);
    if (CHQ[ch] >= 0) return ch;
    sig = CHSIG[ch];
    int k = kids[0];
    int ct = gettype(apply(TR[k], sig), SLOTX[k]);
    int sub[256]; int nsub = NOUT[ct]; int *subp = nsub <= 256 ? sub : xmalloc(nsub * 4);
    for (int i = 0; i < nsub; i++) {
        u64 s2 = sig | apply(BK[k], OUTS[ct][i]);
        subp[i] = L > 1 ? mkchain(s2, kids + 1, L - 1, xi) : -1;
    }
    /* allocate block */
    int base = (int)NQ; CHQ[ch] = base;
    for (int j = 0; j < CHLEN[ch]; j++) {
        u64 f = FPOOL[CHOFF[ch] + j];
        int64_t q = NQ++;
        if (NQ + 1 > QSTCAP) { QSTCAP = QSTCAP ? 2 * QSTCAP : 1 << 20; QTMP_ST = xrealloc(QTMP_ST, QSTCAP * 8); QLEVEL = xrealloc(QLEVEL, QSTCAP * 4); }
        QTMP_ST[q] = QTMP_N; QLEVEL[q] = L;
        for (int i = 0; i < nsub; i++) {
            u64 o = OUTS[ct][i];
            int yv = YBASE[ct] + i;
            if (L == 1) {
                u64 s2 = sig | apply(BK[k], o);
                if ((s2 & XL[xi]) == f) qt_push(yv, -1);
            } else {
                int p = finpos(subp[i], f);
                if (p >= 0) qt_push(yv, CHQ[subp[i]] + p);
            }
        }
        QTMP_ST[q + 1] = QTMP_N;
    }
    if (subp != sub) free(subp);
    return ch;
}

int wg_equations(void) {
    double t0 = now();
    MEMO_ONLY = 1;
    YBASE = xmalloc((NT + 1) * 4); NY = 0;
    for (int t = 0; t < NT; t++) { YBASE[t] = NY; NY += NOUT[t]; }
    YBASE[NT] = NY;
    CHQ = xmalloc((size_t)NCH * 4); memset(CHQ, 0xff, (size_t)NCH * 4);
    NQ = 0; QTMP_N = 0;
    /* Y terms */
    int64_t ycap = 1 << 20; YTQ = xmalloc(ycap * 4); NYT = 0;
    int64_t *ycnt = xmalloc((size_t)NY * 8); memset(ycnt, 0, (size_t)NY * 8);
    /* first pass: create chains; collect (yvar, q) pairs */
    int64_t pcap = 1 << 20, pn = 0; int *pv = xmalloc(pcap * 4), *pq = xmalloc(pcap * 4);
    for (int t = 0; t < NT; t++) {
        int sl[6]; int n = freeslots(t, sl);
        u64 Sv = TS[t]; for (int i = 0; i < n; i++) Sv |= DBIT[sl[i]];
        int xi = TXI[t];
        for (int m = 0; m < (1 << n); m++) {
            int C[6], L = 0; for (int i = 0; i < n; i++) if (m >> i & 1) C[L++] = sl[i];
            if (pn + 64 > pcap) { pcap *= 2; pv = xrealloc(pv, pcap * 4); pq = xrealloc(pq, pcap * 4); }
            if (L == 0) { pv[pn] = yvar(t, Sv & XL[xi]); pq[pn] = -1; pn++; continue; }
            int ch = mkchain(Sv, C, L, xi);
            for (int j = 0; j < CHLEN[ch]; j++) { pv[pn] = yvar(t, FPOOL[CHOFF[ch] + j]); pq[pn] = CHQ[ch] + j; pn++; }
        }
    }
    for (int64_t i = 0; i < pn; i++) ycnt[pv[i]]++;
    YST = xmalloc((size_t)(NY + 1) * 8); YST[0] = 0;
    for (int v = 0; v < NY; v++) YST[v + 1] = YST[v] + ycnt[v];
    NYT = YST[NY]; YTQ = xrealloc(YTQ, NYT * 4);
    for (int v = 0; v < NY; v++) ycnt[v] = YST[v];
    for (int64_t i = 0; i < pn; i++) YTQ[ycnt[pv[i]]++] = pq[i];
    free(pv); free(pq); free(ycnt);
    /* renumber Q by level (stable) so that evaluation can go level by level in parallel */
    int64_t cntl[8] = {0}; for (int64_t q = 0; q < NQ; q++) cntl[QLEVEL[q]]++;
    int64_t startl[8]; startl[0] = 0; for (int l = 1; l < 8; l++) startl[l] = startl[l - 1] + cntl[l - 1];
    int *perm = xmalloc(NQ * 4);
    { int64_t pos[8]; memcpy(pos, startl, sizeof pos); for (int64_t q = 0; q < NQ; q++) perm[q] = (int)pos[QLEVEL[q]]++; }
    QST = xmalloc((NQ + 1) * 8); QTY = xmalloc(QTMP_N * 4); QTQ = xmalloc(QTMP_N * 4);
    int *inv = xmalloc(NQ * 4); for (int64_t q = 0; q < NQ; q++) inv[perm[q]] = (int)q;
    int64_t pos = 0; int *nlev = xmalloc(NQ * 4);
    for (int64_t nq = 0; nq < NQ; nq++) {
        int64_t q = inv[nq]; QST[nq] = pos; nlev[nq] = QLEVEL[q];
        for (int64_t i = QTMP_ST[q]; i < QTMP_ST[q + 1]; i++) { QTY[pos] = QTMP_Y[i]; QTQ[pos] = QTMP_Q[i] >= 0 ? perm[QTMP_Q[i]] : -1; pos++; }
    }
    QST[NQ] = pos; NQT = pos;
    for (int64_t i = 0; i < NYT; i++) if (YTQ[i] >= 0) YTQ[i] = perm[YTQ[i]];
    free(QLEVEL); QLEVEL = nlev; free(perm); free(inv);
    free(QTMP_ST); free(QTMP_Y); free(QTMP_Q); QTMP_ST = NULL; QTMP_Y = QTMP_Q = NULL;
    ROOTVAR = yvar(0, 0);
    if (VERB) fprintf(stderr, " equations: Y %d, Q %ld, Q-terms %ld, Y-terms %ld (%.1fs)\n", NY, (long)NQ, (long)NQT, (long)NYT, now() - t0);
    return NY;
}

/* level boundaries */
static int64_t LEVST[9];
static void levels(void) {
    for (int l = 0; l < 9; l++) LEVST[l] = 0;
    int64_t c[9] = {0}; for (int64_t q = 0; q < NQ; q++) c[QLEVEL[q]]++;
    LEVST[0] = 0; for (int l = 1; l < 9; l++) LEVST[l] = LEVST[l - 1] + c[l - 1];
}

/* ---------------- float evaluation (library API) ---------------- */
static double *QV, *DQV;
void wg_info(long *out) {
    out[0] = NT; out[1] = NY; out[2] = NQ; out[3] = NQT; out[4] = NYT; out[5] = ROOTVAR; out[6] = ROUNDS; out[7] = NCH; out[8] = NXL;
}
static void evalQ(const double *Y) {
    if (!QV) { QV = xmalloc(NQ * 8); levels(); }
    for (int l = 1; l <= 6; l++) {
        #pragma omp parallel for schedule(dynamic, 4096)
        for (int64_t q = LEVST[l]; q < LEVST[l + 1]; q++) {
            double s = 0;
            for (int64_t i = QST[q]; i < QST[q + 1]; i++) s += Y[QTY[i]] * (QTQ[i] < 0 ? 1.0 : QV[QTQ[i]]);
            QV[q] = s;
        }
    }
}
/* out = x * F(Y) */
void wg_phi(double x, const double *Y, double *out) {
    evalQ(Y);
    #pragma omp parallel for schedule(dynamic, 4096)
    for (int v = 0; v < NY; v++) {
        double s = 0; for (int64_t i = YST[v]; i < YST[v + 1]; i++) s += YTQ[i] < 0 ? 1.0 : QV[YTQ[i]];
        out[v] = x * s;
    }
}
/* out = J(x,Y) V ; requires wg_phi(x,Y,...) called with the same Y just before (QV cached) */
void wg_jvp(double x, const double *Y, const double *V, double *out) {
    if (!DQV) DQV = xmalloc(NQ * 8);
    for (int l = 1; l <= 6; l++) {
        #pragma omp parallel for schedule(dynamic, 4096)
        for (int64_t q = LEVST[l]; q < LEVST[l + 1]; q++) {
            double s = 0;
            for (int64_t i = QST[q]; i < QST[q + 1]; i++) {
                int b = QTQ[i];
                if (b < 0) s += V[QTY[i]]; else s += V[QTY[i]] * QV[b] + Y[QTY[i]] * DQV[b];
            }
            DQV[q] = s;
        }
    }
    #pragma omp parallel for schedule(dynamic, 4096)
    for (int v = 0; v < NY; v++) {
        double s = 0; for (int64_t i = YST[v]; i < YST[v + 1]; i++) if (YTQ[i] >= 0) s += DQV[YTQ[i]];
        out[v] = x * s;
    }
}
/* out = J(x,Y)^T U  (reverse mode); requires QV cached for Y */
void wg_vjp(double x, const double *Y, const double *U, double *out) {
    if (!DQV) DQV = xmalloc(NQ * 8);
    memset(DQV, 0, NQ * 8);
    for (int v = 0; v < NY; v++) out[v] = 0;
    for (int v = 0; v < NY; v++) for (int64_t i = YST[v]; i < YST[v + 1]; i++) if (YTQ[i] >= 0) DQV[YTQ[i]] += x * U[v];
    for (int l = 6; l >= 1; l--) {
        for (int64_t q = LEVST[l]; q < LEVST[l + 1]; q++) {
            double g = DQV[q]; if (g == 0) continue;
            for (int64_t i = QST[q]; i < QST[q + 1]; i++) {
                int b = QTQ[i];
                if (b < 0) out[QTY[i]] += g; else { out[QTY[i]] += g * QV[b]; DQV[b] += g * Y[QTY[i]]; }
            }
        }
    }
}
/* Y-variable keys: S, xi (exit-region index; 0 = root), o, type id */
void wg_ykeys(u64 *S, int *xi, u64 *o, int *tid) {
    for (int t = 0; t < NT; t++) for (int i = 0; i < NOUT[t]; i++) {
        int v = YBASE[t] + i; S[v] = TS[t]; xi[v] = TXI[t]; o[v] = OUTS[t][i]; tid[v] = t;
    }
}
void wg_reset(void) {
    if (TMAP.cap) hm_free(&TMAP); if (OMAP.cap) hm_free(&OMAP); if (CMAP.cap) hm_free(&CMAP);
    for (int t = 0; t < NT; t++) free(OUTS[t]);
    free(TS); free(TXI); free(OUTS); free(NOUT); free(COUT); TS = NULL; TXI = NULL; OUTS = NULL; NOUT = COUT = NULL; NT = TCAP = 0;
    free(CHOFF); free(CHLEN); free(CHSIG); free(CHCODE); CHOFF = NULL; CHLEN = NULL; CHSIG = NULL; CHCODE = NULL; NCH = CHCAP = 0;
    free(FPOOL); FPOOL = NULL; FPN = FPCAP = 0;
    free(YBASE); free(CHQ); free(QLEVEL); free(QST); free(QTY); free(QTQ); free(YST); free(YTQ); free(QV); free(DQV);
    YBASE = CHQ = QLEVEL = QTY = QTQ = YTQ = NULL; QST = YST = NULL; QV = DQV = NULL;
    NY = 0; NQ = NQT = NYT = 0; QSTCAP = 0; QTMP_N = QTMP_CAP = 0; MEMO_ONLY = 0;
}
void wg_xl(u64 *xl) { for (int i = 0; i < NXL; i++) xl[i] = XL[i]; }
void wg_cells(int *q, int *s) { for (int i = 0; i < NC; i++) { q[i] = CQ[i]; s[i] = CS[i]; } }
void wg_verbose(int v) { VERB = v; }
/* export the expanded-free factored system: Q (start, y, q), Y (start, q) */
void wg_export(int64_t *qst, int *qty, int *qtq, int64_t *yst, int *ytq, int *qlev) {
    memcpy(qst, QST, (NQ + 1) * 8); memcpy(qty, QTY, NQT * 4); memcpy(qtq, QTQ, NQT * 4);
    memcpy(yst, YST, (NY + 1) * 8); memcpy(ytq, YTQ, NYT * 4); memcpy(qlev, QLEVEL, NQ * 4);
}

/* ---------------- exact checker ----------------
 * certificate file: header lines, then NY lines "S X o num" (hex masks: entry state, exit
 * region (0 for the root), exit state; decimal num), bit i = i-th cell of the spec,
 * y = num / 2^K (num < 2^(K+8), K <= 104).  x0 = A/B.  Checks, in exact integer arithmetic:
 *   (1) every Y-variable of the rebuilt closure has a value, values > 0;
 *   (2) Q-dependencies form a DAG (each Q term refers to a Q of strictly lower level);
 *   (3) with Qnum computed bottom-up as sum of ceil(ynum*Qnum/2^K) (so Q >= exact chain sum),
 *       B*ynum_v >= A*sum_terms(Qnum or 2^K)   for every Y-variable v.
 */
#ifdef WGRAM_MAIN
static int parse_u128(const char *s, u128 *out) {
    u128 r = 0; if (!*s) return 0;
    for (; *s; s++) { if (*s < '0' || *s > '9') return 0; u128 r2 = r * 10 + (*s - '0'); if (r2 / 10 != r) return 0; r = r2; }
    *out = r; return 1;
}
static void u128str(u128 v, char *buf) {
    char t[64]; int n = 0; if (!v) t[n++] = '0'; while (v) { t[n++] = '0' + (int)(v % 10); v /= 10; }
    for (int i = 0; i < n; i++) buf[i] = t[n - 1 - i]; buf[n] = 0;
}
/* full 256-bit product of two 128-bit integers */
static void mul128(u128 a, u128 b, u128 *hi, u128 *lo) {
    u64 a0 = (u64)a, a1 = (u64)(a >> 64), b0 = (u64)b, b1 = (u64)(b >> 64);
    u128 p00 = (u128)a0 * b0, p01 = (u128)a0 * b1, p10 = (u128)a1 * b0, p11 = (u128)a1 * b1;
    u128 mid = (p00 >> 64) + (u64)p01 + (u64)p10;
    *lo = (u128)(u64)p00 | (mid << 64);
    *hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
}
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: wgram SPEC CERT\n"); return 2; }
    double t0 = now();
    wg_load_spec(argv[1]);
    wg_closure(); wg_equations(); levels();
    FILE *f = fopen(argv[2], "r"); if (!f) die("cannot open certificate");
    char line[512]; u128 A = 0, Bd = 0; int K = -1; long ny = -1;
    char sa[128], sb[128];
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#') continue;
        if (sscanf(line, "x0 %127[0-9]/%127[0-9]", sa, sb) == 2) { if (!parse_u128(sa, &A) || !parse_u128(sb, &Bd)) die("bad x0"); continue; }
        if (sscanf(line, "K %d", &K) == 1) continue;
        if (sscanf(line, "NY %ld", &ny) == 1) break;
    }
    if (!A || !Bd || K < 1 || K > 104 || ny < 0) die("bad certificate header");
    if (A >= ((u128)1 << 64) || Bd >= ((u128)1 << 64)) die("x0 too large for checker");
    if (ny != NY) { fprintf(stderr, "certificate has %ld Y-variables, closure has %d\n", ny, NY); return 1; }
    /* numerators: unsigned 128-bit, required < 2^(K+8) (values < 256) */
    const u128 ONE = (u128)1 << K, VMAX = (u128)1 << (K + 8), QMAX = (u128)1 << 124;
    u128 *yn = xmalloc((size_t)NY * 16); char *have = xmalloc(NY); memset(have, 0, NY);
    for (long i = 0; i < ny; i++) {
        unsigned long long S, X, o; char snum[128]; u128 num; int xi = -1;
        if (!fgets(line, sizeof line, f) || sscanf(line, "%llx %llx %llx %127s", &S, &X, &o, snum) != 4 || !parse_u128(snum, &num)) die("bad certificate line");
        for (int j = 0; j < NXL; j++) if (XL[j] == X) xi = j;
        if (xi < 0) die("unknown exit region");
        int32_t t = hm_get(&TMAP, S, 0, xi); if (t < 0) die("certificate type not in closure");
        int v = yvar(t, o);
        if (have[v]) die("duplicate certificate entry");
        if (num == 0 || num >= VMAX) die("value out of range");
        have[v] = 1; yn[v] = num;
    }
    fclose(f);
    for (int v = 0; v < NY; v++) if (!have[v]) die("missing Y value");
    /* (2) DAG check: every Q term refers to a Q of strictly smaller level; level>=1; level-1 terms are single */
    for (int64_t q = 0; q < NQ; q++) for (int64_t i = QST[q]; i < QST[q + 1]; i++) {
        int b = QTQ[i];
        if (QTY[i] < 0 || QTY[i] >= NY) die("bad Y index in Q term");
        if (b >= 0 && (b >= NQ || !(QLEVEL[b] < QLEVEL[q] && QLEVEL[b] >= 1))) die("Q dependency not decreasing: not a DAG");
        if (b < 0 && QLEVEL[q] != 1) die("single term above level 1");
        if (b >= 0 && QLEVEL[q] == 1) die("level-1 Q refers to Q");
    }
    for (int64_t q = 1; q < NQ; q++) if (QLEVEL[q] < QLEVEL[q - 1]) die("levels not sorted");
    /* (3) exact: Qnum = sum of ceil(ynum*Qnum / 2^K) (256-bit products) => Q >= exact chain sum */
    u128 *qn = xmalloc(NQ * 16);
    for (int64_t q = 0; q < NQ; q++) {      /* levels ascending => dependencies already done */
        u128 s = 0;
        for (int64_t i = QST[q]; i < QST[q + 1]; i++) {
            u128 term;
            if (QTQ[i] < 0) term = yn[QTY[i]];
            else {
                u128 hi, lo; mul128(yn[QTY[i]], qn[QTQ[i]], &hi, &lo);
                u128 add = ONE - 1, lo2 = lo + add; if (lo2 < lo) hi++;
                if (hi >> K) die("Q product overflow");
                term = (hi << (128 - K)) | (lo2 >> K);
            }
            if (term >= QMAX) die("Q term overflow");   /* test before adding, so s cannot wrap */
            s += term; if (s >= QMAX) die("Q value overflow");
        }
        qn[q] = s;
    }
    double worst = 0; int worstv = -1; long nfail = 0;
    for (int v = 0; v < NY; v++) {
        u128 s = 0;
        for (int64_t i = YST[v]; i < YST[v + 1]; i++) { s += YTQ[i] < 0 ? ONE : qn[YTQ[i]]; if (s >= QMAX) die("Y sum overflow"); }
        u128 lh, ll, rh, rl; mul128(A, s, &lh, &ll); mul128(Bd, yn[v], &rh, &rl);
        int gt = lh > rh || (lh == rh && ll > rl);
        if (gt) { nfail++; if (nfail < 5) fprintf(stderr, "FAIL at Y var %d\n", v); }
        long double L = (long double)lh * 0x1p128L + (long double)ll, Rr = (long double)rh * 0x1p128L + (long double)rl;
        double r = (double)(L / Rr); if (r > worst) { worst = r; worstv = v; }
    }
    char sA[64], sB[64]; u128str(A, sA); u128str(Bd, sB);
    printf("spec %s: types %d, Y-vars %d, Q-vars %ld, Q-terms %ld, Y-terms %ld\n", argv[1], NT, NY, (long)NQ, (long)NQT, (long)NYT);
    printf("x0 = %s/%s, K = %d\n", sA, sB, K);
    printf("Q-dependency DAG: OK (levels strictly decrease along every x-free edge)\n");
    printf("closure coverage: all %d Y-variables have certificate values\n", NY);
    printf("%s: %ld failures; worst ratio x0*F_v(y)/y_v = %.10f (var %d); root y = %.6f; time %.1fs\n",
           nfail ? "CERTIFICATE INVALID" : "CERTIFICATE VALID", nfail, worst, worstv, (double)((long double)yn[ROOTVAR] / (long double)ONE), now() - t0);
    return nfail ? 1 : 0;
}
#endif
