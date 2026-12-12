/* test_ctx.c -- checks the certain-kill table against real histories (independent of trimming).
 * usage: test_ctx d ranks Lmax Pmax
 * For every canonical stored string sigma (length 2..Lmax, self-avoiding), every self-avoiding history
 * h = prefix . sigma with |prefix| <= Pmax, every stored index 1 <= j <= L-1, exit x = t_{j+1} and every
 * other non-back direction y at u_j: compute the true context of h at u_j and whether rank(x) < rank(y).
 * soundness : table says certain  =>  strict kill in every realised context   (must hold)
 * exactness : strict kill in every realised context (|prefix| <= Pmax)  =>  table says certain
 *             (holds once Pmax is large enough; notes section 5 claims the table is exact)
 */
#include "zdcommon.h"

static int L, P;
static int T[32];               /* sigma */
static int allkill[32][2 * MAXD];  /* per (j, y): AND over histories */
static int pre[32]; static int npre;
static vtx used[64]; static int nused;
static long long nhist;

static void eval_history(void) {
    /* full history steps: prefix (oldest first) then sigma */
    int H[64], n = 0;
    for (int k = npre - 1; k >= 0; k--) H[n++] = pre[k];   /* pre[] stored newest-first */
    for (int k = 0; k < L; k++) H[n++] = T[k];
    nhist++;
    recency R; R.r = 0;
    for (int k = 0; k < npre; k++) rec_push(&R, H[k]);
    for (int j = 1; j <= L - 1; j++) {
        rec_push(&R, T[j - 1]);
        int idx = npre + j - 1;               /* index of t_j in H */
        int turn = idx >= 1 && ((H[idx - 1] >> 1) != (H[idx] >> 1));
        int x = T[j];
        int cx = rec_code(&R, x);
        for (int y = 0; y < 2 * D; y++) {
            if (y == x || y == (T[j - 1] ^ 1)) continue;
            int cy = rec_code(&R, y);
            int kill = rank_of(turn, cx, R.r) < rank_of(turn, cy, R.r);
            if (!kill) allkill[j][y] = 0;
        }
    }
}

static void dfs_prefix(vtx cur) {
    eval_history();
    if (npre == P) return;
    for (int s = 0; s < 2 * D; s++) {
        vtx w = cur; vstep(&w, s ^ 1);         /* vertex before cur along step s */
        int ok = 1; for (int i = 0; i < nused; i++) if (veq(&w, &used[i])) { ok = 0; break; }
        if (!ok) continue;
        used[nused++] = w; pre[npre++] = s;
        dfs_prefix(w);
        npre--; nused--;
    }
}

static long long nsig, nsound_bad, nexact_bad, ncertain;

static void test_sigma(void) {
    /* self-avoidance of sigma itself */
    vtx u[32]; memset(u, 0, sizeof u);
    for (int i = 0; i < L; i++) { u[i + 1] = u[i]; vstep(&u[i + 1], T[i]); }
    for (int a = 0; a <= L; a++) for (int b = a + 1; b <= L; b++) if (veq(&u[a], &u[b])) return;
    /* canonical only */
    int c[32]; uint64_t k = canon_key(T, L); decode_key(k, c);
    for (int i = 0; i < L; i++) if (c[i] != T[i]) return;
    nsig++;
    for (int j = 0; j < 32; j++) for (int y = 0; y < 2 * D; y++) allkill[j][y] = 1;
    nused = 0; for (int i = 0; i <= L; i++) used[nused++] = u[i];
    npre = 0;
    dfs_prefix(u[0]);
    recency R; R.r = 0;
    for (int j = 1; j <= L - 1; j++) {
        rec_push(&R, T[j - 1]);
        int ctx = (j == 1) ? CTX_J1 : (((T[j - 2] >> 1) != (T[j - 1] >> 1)) ? CTX_TURN : CTX_STR);
        int x = T[j], xc = rec_code(&R, x);
        for (int y = 0; y < 2 * D; y++) {
            if (y == x || y == (T[j - 1] ^ 1)) continue;
            int yc = rec_code(&R, y), UN = 2 * D - 1;
            int rel = (xc == UN && yc == UN && (x >> 1) == (y >> 1));
            int cert = CK[ctx][R.r][xc][yc][rel];
            ncertain += cert;
            if (cert && !allkill[j][y]) { nsound_bad++; if (nsound_bad < 5) { fprintf(stderr, "UNSOUND sigma"); for (int i = 0; i < L; i++) fprintf(stderr, " %d", T[i]); fprintf(stderr, " j=%d y=%d\n", j, y); } }
            if (!cert && allkill[j][y]) nexact_bad++;
        }
    }
}

static void gen(int len) {
    if (len == L) { test_sigma(); return; }
    for (int s = 0; s < 2 * D; s++) { if (len && s == (T[len - 1] ^ 1)) continue; T[len] = s; gen(len + 1); }
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: test_ctx d ranks Lmax Pmax\n"); return 1; }
    D = atoi(argv[1]); if (parse_ranks(argv[2])) return 1; int Lmax = atoi(argv[3]); P = atoi(argv[4]);
    BITS = 4; build_ck();
    for (L = 2; L <= Lmax; L++) gen(0);
    printf("test_ctx d=%d ranks=\"%s\" Lmax=%d Pmax=%d: %lld canonical stored strings, %lld histories, %lld certain (j,y) pairs\n",
           D, argv[2], Lmax, P, nsig, nhist, ncertain);
    printf("  soundness failures (certain but some real history does not kill): %lld\n", nsound_bad);
    printf("  exactness gaps (every real history with prefix <= Pmax kills, table not certain): %lld\n", nexact_bad);
    return nsound_bad ? 2 : 0;
}
