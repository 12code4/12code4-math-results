/* Referee harness for --lean2 (machine 3, 2026-11-27).  Includes the code under review unchanged and, for each
 * span W <= WMAX of one start class:
 *   1. builds the lean tables (lean_build) and the exact matrix (tm_build) from the same gen();
 *   2. STRUCT: per stage, state count and move count (edges + completions) of both;
 *   3. LSER: the series b_{n,W}^{ij}, n <= NMAX, propagated exactly (uint64, overflow-checked) on the LEAN tables,
 *      for comparison with the independent brute force (brute.c) and with --series (tm_build);
 *   4. RES: lean_cert(L, x) against eval_cert(tm, x, 1): Plo, Phi, chi, theta, rows compared bit for bit, plus
 *      the certified flag.
 * Optional mutation (MUT=1 env): change the weight exponent of one move in a middle stage of the lean tables before
 * steps 3-4, to show that the comparison detects a wrong table.
 * Usage: lean_harness LAT HA HB SC SD START WMAX NMAX XHEX
 */
#define main bper_main
#include "../bridges_per.c"
#undef main

static void add64(uint64_t *p, uint64_t v) { uint64_t s = *p + v; if (s < *p) die("series overflow"); *p = s; }

int main(int argc, char **argv) {
    if (argc < 10) { fprintf(stderr, "usage: lean_harness LAT HA HB SC SD START WMAX NMAX XHEX\n"); return 1; }
    read_lat(argv[1]);
    HA = atol(argv[2]); HB = atol(argv[3]); SC = atol(argv[4]); SD = atol(argv[5]);
    int ci = atoi(argv[6]), Wmax = atoi(argv[7]), NM = atoi(argv[8]);
    double x = strtod(argv[9], NULL);
    int mut = getenv("MUT") ? atoi(getenv("MUT")) : 0;
    omp_set_num_threads(1);
    printf("# lean_harness %s h=%ldx+%ldy s=%ldx+%ldy start=%d Wmax=%d NMAX=%d x=%a mut=%d\n", argv[1], HA, HB, SC, SD, ci, Wmax, NM, x, mut);
    int L1 = NM + 1;
    for (int W = 1; W <= Wmax; W++) {
        if (!has_top(ci, W)) continue;
        LInfo li; LStage *L = lean_build(ci, W, 0, &li);
        TM *tm = tm_build(ci, W);
        int P = li.P, sbad = 0;
        if (tm->P != P) die("P differs");
        for (int p = 0; p < P; p++) {
            uint64_t ne = tm->sg[p].nedge + tm->sg[p].ncomp;
            if (L[p].n != tm->S[p].n || L[p].nm != ne) sbad++;
        }
        printf("STRUCT i=%d W=%d P=%d closed=%d dropped=%llu lean_states=%llu tm_states=%llu stage_mismatch=%d\n", ci, W, P, li.closed,
               (unsigned long long)li.dropped, (unsigned long long)li.total, (unsigned long long)tm->nstates, sbad);
        if (mut && P > 2) {   /* mutation: flip the weight of the first non-completion move of stage P/2 */
            LStage *A = &L[P / 2];
            for (uint64_t m = 0; m < A->nm; m++) if (!(A->mv[m] & 0x80000000u)) {
                uint32_t e = (A->mv[m] >> 29) & 3; uint32_t e2 = e == 2 ? 1 : e + 1;
                A->mv[m] = (A->mv[m] & ~(3u << 29)) | (e2 << 29); break;
            }
        }
        /* series on the lean tables */
        uint64_t cnt[MAXC][64]; memset(cnt, 0, sizeof cnt);
        if (L1 > 64) die("NMAX too large");
        uint64_t *f = xcalloc((size_t)L[0].n * L1, 8);
        f[0] = 1;
        for (int row = 0; row <= NM + 1; row++) {
            int any = 0;
            for (int p = 0; p < P; p++) {
                uint32_t nn = L[(p + 1) % P].n;
                uint64_t *g = xcalloc((size_t)nn * L1, 8), m = 0;
                for (uint32_t s = 0; s < L[p].n; s++) {
                    uint32_t c = L[p].cnt[s];
                    for (uint32_t k = 0; k < c; k++, m++) {
                        uint32_t code = L[p].mv[m], e = (code >> 29) & 3, t = code & 0x1fffffffu;
                        uint64_t *src = f + (size_t)s * L1;
                        if (code & 0x80000000u) { for (int n = 0; n + (int)e < L1; n++) add64(&cnt[t][n + e], src[n]); }
                        else { uint64_t *dst = g + (size_t)t * L1; for (int n = 0; n + (int)e < L1; n++) add64(&dst[n + e], src[n]); }
                    }
                }
                if (m != L[p].nm) die("move walk does not cover the stage");
                free(f); f = g;
                for (size_t z = 0; z < (size_t)nn * L1; z++) if (f[z]) { any = 1; break; }
            }
            if (!any) break;
            if (row == NM + 1) die("series did not terminate: a row without weight?");
        }
        free(f);
        for (int j = 0; j < C; j++) {
            int nz = 0; for (int n = 0; n < L1; n++) nz |= cnt[j][n] != 0;
            if (!nz) continue;
            printf("LSER %d %d %d", ci, W, j);
            for (int n = 0; n < L1; n++) printf(" %llu", (unsigned long long)cnt[j][n]);
            printf("\n");
        }
        /* two-sided values: lean_cert against eval_cert(full = 1) */
        Res a = lean_cert(L, P, x), b = eval_cert(tm, x, 1);
        int same = a.certified == b.certified && a.rows == b.rows && a.theta == b.theta;
        for (int j = 0; j < C; j++) same &= a.Plo[j] == b.Plo[j] && a.Phi[j] == b.Phi[j] && a.chi[j] == b.chi[j];
        printf("RES i=%d W=%d certified=%d/%d rows=%d/%d theta=%a/%a bit_identical=%d\n", ci, W, a.certified, b.certified, a.rows, b.rows, a.theta, b.theta, same);
        for (int j = 0; j < C; j++) if (a.Phi[j] > 0 || b.Phi[j] > 0)
            printf("LCERT %d %d %d %a %a %a %a\n", ci, W, j, a.Plo[j], a.Phi[j], a.chi[j], a.theta);
        fflush(stdout);
        lean_free(L, &li); tm_free(tm);
    }
    return 0;
}
