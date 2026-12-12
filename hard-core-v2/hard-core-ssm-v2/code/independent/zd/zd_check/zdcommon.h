/* zdcommon.h -- independent checker (indep-zd-check, 2026-12-07).
 * Written from notes/kill-rule-zd.md (sections 2.3, 3, 5) and paper/draft.tex only.
 *
 * Steps of Z^d: dir in 0..2d-1, axis = dir>>1, sign bit = dir&1 (0: +e_axis, 1: -e_axis).
 * Recency-frame rank rule with per-position ranks (rank string of 4d+1 integers):
 *   turn block     : S F2 B2 F3 B3 ... Fd Bd U          (2d numbers)
 *   straight block : S F2 B2 F3 B3 ... Fd Bd O P        (2d+1 numbers)
 * Class codes used below: S = 0, F_k = 2k-3, B_k = 2k-2 (2<=k<=d), U = 2d-1 (unseen / unused).
 * In the straight block U is O (index 2d-1) if >= 2 axes used, P (index 2d) if one axis used.
 */
#ifndef ZDCOMMON_H
#define ZDCOMMON_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXD 6
#define MAXK 20
#define MAXL (MAXK)
static int BITS = 4; /* bits per stored step in a key: 3 for d <= 3, else 4; needs BITS*(K-1) <= 64 */

static int D, K;
static int RT[2 * MAXD];      /* turn ranks, index = class code (U = 2D-1) */
static int RS[2 * MAXD + 1];  /* straight ranks, O = 2D-1, P = 2D */

enum { CTX_J1 = 0, CTX_TURN = 1, CTX_STR = 2 };
/* certain-kill table CK[ctx][r][xc][yc][rel]; xc,yc in 0..2D-1 (2D-1 = UNSEEN); rel: both unseen & same axis */
static unsigned char CK[3][MAXD + 1][2 * MAXD][2 * MAXD][2];

static int parse_ranks(const char *s) {
    int v[4 * MAXD + 1], n = 0;
    const char *p = s;
    while (*p && n < 4 * MAXD + 1) {
        char *e; long x = strtol(p, &e, 10);
        if (e == p) { p++; continue; }
        v[n++] = (int)x; p = e;
    }
    if (n != 4 * D + 1) { fprintf(stderr, "rank string needs %d integers, got %d\n", 4 * D + 1, n); return -1; }
    for (int i = 0; i < 2 * D; i++) RT[i] = v[i];
    for (int i = 0; i < 2 * D + 1; i++) RS[i] = v[2 * D + i];
    return 0;
}

/* rank of a class code in a context; nused = total axes used in the (full or hypothetical) history */
static inline int rank_of(int turn, int code, int nused) {
    if (turn) return RT[code];
    if (code == 2 * D - 1) return nused >= 2 ? RS[2 * D - 1] : RS[2 * D];
    return RS[code];
}

/* Is "rank(x) < rank(y)" certain for every history compatible with the stored part?
 * ctx: CTX_J1 (stored index j=1: only one stored step before; previous step unknown),
 *      CTX_TURN / CTX_STR (j>=2, flag known from stored steps).
 * r: number of distinct axes in the stored steps t_1..t_j.
 * xc, yc: class codes w.r.t. the stored recency list, or UNSEEN = 2D-1.
 * rel: 1 if both unseen and on the same axis (then y = -x).
 * Histories: the stored recency list is extended by m distinct unseen axes with signs (0<=m<=D-r);
 * for CTX_J1: straight with any m, or turn with m>=1 (previous step = first extension entry). */
static int certain_enum(int ctx, int r, int xc, int yc, int rel) {
    const int UN = 2 * D - 1, nu = D - r;
    int xun = (xc == UN), yun = (yc == UN);
    /* relevant unseen axes: axis 0 = axis of x if x unseen (reference direction x), else axis of y
       (reference y); axis 1 = axis of y if both unseen on different axes (reference y). */
    int nax = (xun && yun) ? (rel ? 1 : 2) : ((xun || yun) ? 1 : 0);
    if (nax > nu) return 1; /* impossible configuration (never queried) */
    for (int opt = 0; opt < 2; opt++) {
        int turn, mlo;
        if (ctx == CTX_J1) { if (opt == 0) { turn = 0; mlo = 0; } else { turn = 1; mlo = 1; } }
        else { if (opt == 1) break; turn = (ctx == CTX_TURN); mlo = 0; }
#ifdef MUTANT1
        if (ctx == CTX_J1 && opt == 1) break; /* mutant: forget the turn contexts at j = 1 */
#endif
#ifdef MUTANT2
        if (mlo == 0 && 0) {}
        { int mm = nu; (void)mm; }
#endif
        for (int m = mlo; m <= (
#ifdef MUTANT2
             0 /* mutant: ignore extensions */
#else
             nu
#endif
             ); m++) {
            int p0max = nax >= 1 ? m : 0, p1max = nax >= 2 ? m : 0;
            for (int p0 = 0; p0 <= p0max; p0++)
            for (int s0 = 0; s0 < (p0 ? 2 : 1); s0++)
            for (int p1 = 0; p1 <= p1max; p1++)
            for (int s1 = 0; s1 < (p1 ? 2 : 1); s1++) {
                if (p0 && p1 && p0 == p1) continue;
                int placed = (p0 > 0) + (p1 > 0);
                /* the other m - placed extension entries use unseen axes other than the relevant ones */
                if (m - placed > nu - nax) continue;
                int cx, cy;
                /* sign s = 0: extension entry equals the reference direction of that axis */
                if (!xun) cx = xc;
                else cx = p0 ? (s0 == 0 ? 2 * (r + p0) - 3 : 2 * (r + p0) - 2) : UN;
                if (!yun) cy = yc;
                else if (xun && rel) cy = p0 ? (s0 == 0 ? 2 * (r + p0) - 2 : 2 * (r + p0) - 3) : UN; /* y = -x */
                else if (!xun) cy = p0 ? (s0 == 0 ? 2 * (r + p0) - 3 : 2 * (r + p0) - 2) : UN;
                else cy = p1 ? (s1 == 0 ? 2 * (r + p1) - 3 : 2 * (r + p1) - 2) : UN;
                int nused = r + m;
                if (!(rank_of(turn, cx, nused) < rank_of(turn, cy, nused))) return 0;
            }
        }
    }
    return 1;
}

static void build_ck(void) {
    for (int ctx = 0; ctx < 3; ctx++)
        for (int r = 1; r <= D; r++)
            for (int xc = 0; xc < 2 * D; xc++)
                for (int yc = 0; yc < 2 * D; yc++)
                    for (int rel = 0; rel < 2; rel++) {
                        int UN = 2 * D - 1, ok = 1;
                        if (xc != UN && xc > 2 * r - 2) ok = 0;
                        if (yc != UN && yc > 2 * r - 2) ok = 0;
                        if (rel && !(xc == UN && yc == UN)) ok = 0;
                        if (ctx == CTX_J1 && r != 1) ok = 0;
                        if (ctx == CTX_TURN && r < 2) ok = 0;
                        CK[ctx][r][xc][yc][rel] = ok ? (unsigned char)certain_enum(ctx, r, xc, yc, rel) : 0;
                    }
}

/* ---------- geometry ---------- */
typedef struct { signed char c[MAXD]; } vtx;
static inline void vstep(vtx *v, int dir) { v->c[dir >> 1] += (dir & 1) ? -1 : 1; }
static inline int vdist(const vtx *a, const vtx *b) {
    int s = 0; for (int i = 0; i < D; i++) { int t = a->c[i] - b->c[i]; s += t < 0 ? -t : t; } return s;
}
static inline int veq(const vtx *a, const vtx *b) { for (int i = 0; i < D; i++) if (a->c[i] != b->c[i]) return 0; return 1; }
/* direction from a to b if adjacent, else -1 */
static inline int vdir(const vtx *a, const vtx *b) {
    int ax = -1, sg = 0;
    for (int i = 0; i < D; i++) { int t = b->c[i] - a->c[i];
        if (t == 0) continue;
        if (ax >= 0 || (t != 1 && t != -1)) return -1;
        ax = i; sg = (t == -1);
    }
    return ax < 0 ? -1 : 2 * ax + sg;
}

/* recency info after a step sequence: list of dirs, most recent first */
typedef struct { int r; int list[MAXD]; } recency;
static inline void rec_push(recency *R, int dir) {
    int ax = dir >> 1, pos = -1;
    for (int k = 0; k < R->r; k++) if ((R->list[k] >> 1) == ax) { pos = k; break; }
    if (pos < 0) pos = R->r++;
    for (int k = pos; k > 0; k--) R->list[k] = R->list[k - 1];
    R->list[0] = dir;
}
/* class code of direction z relative to list (UNSEEN = 2D-1); z must not be -list[0] */
static inline int rec_code(const recency *R, int z) {
    for (int k = 0; k < R->r; k++) if ((R->list[k] >> 1) == (z >> 1)) {
        if (k == 0) return z == R->list[0] ? 0 : -2; /* -2: back direction (error) */
        int kk = k + 1; return z == R->list[k] ? 2 * kk - 3 : 2 * kk - 2;
    }
    return 2 * D - 1;
}

/* ---------- unlumped step function ----------
 * stored steps t[0..L-1] (t[0] oldest), stored vertices u_0..u_L with u_0 = origin.
 * Returns 1 and writes the trimmed new string to nt/nL if step e is accepted, 0 if rejected. */
static int step_fn(const int *t, int L, int e, int *nt, int *nL) {
    vtx u[MAXL + 2]; memset(u, 0, sizeof u);
    for (int i = 0; i < L; i++) { u[i + 1] = u[i]; vstep(&u[i + 1], t[i]); }
    vtx w = u[L]; vstep(&w, e);
    for (int i = 0; i < L; i++) if (veq(&w, &u[i])) return 0;           /* R1 */
    if (L >= 2) {
        recency R; R.r = 0;
        for (int j = 1; j <= L - 1; j++) {                                 /* stored index j: vertex u_j */
            rec_push(&R, t[j - 1]);                                        /* step t_j = u_j - u_{j-1} */
            int y = vdir(&u[j], &w);
            if (y < 0) continue;
            int x = t[j];                                                  /* exit t_{j+1} */
            int ctx = (j == 1) ? CTX_J1 : (((t[j - 2] >> 1) != (t[j - 1] >> 1)) ? CTX_TURN : CTX_STR);
            int xc = rec_code(&R, x), yc = rec_code(&R, y);
            if (xc < 0 || yc < 0) { fprintf(stderr, "internal: back direction in R2\n"); exit(3); }
            int UN = 2 * D - 1, rel = (xc == UN && yc == UN && (x >> 1) == (y >> 1));
            if (CK[ctx][R.r][xc][yc][rel]) return 0;                       /* R2 certain kill */
        }
    }
    /* append and trim (Lemma T): drop oldest while (#steps) + |u_oldest - u_current|_1 > K */
    int n = L + 1, st = 0;
    u[L + 1] = w;
    while (n + vdist(&u[st], &u[L + 1]) > K) { st++; n--; }
    for (int i = 0; i < n; i++) nt[i] = (st + i < L) ? t[st + i] : e;
    *nL = n;
    return 1;
}

/* canonical form: scan from the most recent step backwards; axes renamed 0,1,2,... in order of
 * appearance in that scan, sign flipped so that the most recent use of every axis is positive. */
static inline uint64_t canon_key(const int *t, int L) {
    int amap[MAXD], flip[MAXD], nx = 0;
    for (int i = 0; i < D; i++) amap[i] = -1;
    uint64_t key = 0;
    for (int i = L - 1; i >= 0; i--) {
        int ax = t[i] >> 1;
        if (amap[ax] < 0) { amap[ax] = nx++; flip[ax] = t[i] & 1; }
        int nd = (amap[ax] << 1) | ((t[i] & 1) ^ flip[ax]);
        key |= (uint64_t)(nd + 1) << (BITS * i);
    }
    return key;
}
static inline int decode_key(uint64_t key, int *t) {
    int L = 0;
    const uint64_t mask = (1u << BITS) - 1;
    while (L < 64 / BITS && ((key >> (BITS * L)) & mask)) { t[L] = (int)((key >> (BITS * L)) & mask) - 1; L++; }
    return L;
}

#endif
