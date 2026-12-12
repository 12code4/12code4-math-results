/* check3/enum.c -- in-degree histogram of ALL orientations of the m x k torus layer.
 *
 * Layer graph: vertices Z_m x Z_k (site s = x*k + y); for every vertex x and every
 * generator e1, e2 an edge {x, x+e_i}.  For a side of length 2 this produces two
 * distinct parallel edges (Cayley multigraph with generators +-e_i), as required.
 * E = 2mk edges, V = mk <= 16 vertices.
 *
 * Method: brute-force enumeration of all 2^E orientations in Gray-code order.
 * The in-degree vector is kept packed in 3-bit fields of a 64-bit word D; flipping
 * edge j changes two fields by +-1, i.e. D += +-delta[j].  Fields stay in 0..4, so
 * no carries cross fields.  Whenever every field lies in {1,2,3} the orientation is
 * counted in bin idx(d) = sum_s (d_s - 1) 3^s.  Output: 3^V uint32 counts
 * N[idx] = #orientations with in-degree vector d  (each bin < 2^32 since the bins
 * sum to at most 2^E = 2^32 and >1 bin is nonzero).  Exact: every orientation is
 * visited exactly once (Gray code is a bijection on {0,1}^E).
 *
 * usage: enum m k out.bin [threads]   (threads = 1 or 2; thread t fixes the last edge's bit = t)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>

static int m, k, V, E;
static int eu[64], ev[64];
static uint64_t delta[64];
static uint64_t Lmask, Hmask;
static uint32_t tab[4096];
static uint64_t nbins;

typedef struct { int fixbit; int nfree; uint32_t *hist; uint64_t nvalid; } job_t;

static void *run(void *arg) {
    job_t *J = (job_t *)arg;
    uint64_t D = 0;
    /* initial orientation: all free bits 0 (edge oriented eu->ev), last edge = fixbit when splitting */
    for (int j = 0; j < E; j++) {
        int bit = (j == E - 1 && J->nfree < E) ? J->fixbit : 0;
        int head = bit ? eu[j] : ev[j];
        D += (uint64_t)1 << (3 * head);
    }
    uint32_t *h = J->hist;
    uint64_t total = (uint64_t)1 << J->nfree, nvalid = 0;
    for (uint64_t i = 0;; i++) {
        /* record */
        if (!(D & Hmask) && (((D | (D >> 1) | (D >> 2)) & Lmask) == Lmask)) {
            uint64_t X = D - Lmask;
            uint64_t idx = (uint64_t)tab[X & 0xFFF] + 81ULL * tab[(X >> 12) & 0xFFF]
                         + 6561ULL * tab[(X >> 24) & 0xFFF] + 531441ULL * tab[(X >> 36) & 0xFFF];
            h[idx]++;
            nvalid++;
        }
        if (i + 1 == total) break;
        int j = __builtin_ctzll(i + 1);
        uint64_t g = (i + 1) ^ ((i + 1) >> 1);
        if ((g >> j) & 1) D += delta[j]; else D -= delta[j];
    }
    J->nvalid = nvalid;
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: enum m k out.bin [threads]\n"); return 1; }
    m = atoi(argv[1]); k = atoi(argv[2]);
    int threads = argc > 4 ? atoi(argv[4]) : 1;
    V = m * k; E = 2 * V;
    if (V > 16 || E > 32) { fprintf(stderr, "too big\n"); return 1; }
    int e = 0;
    for (int x = 0; x < m; x++) for (int y = 0; y < k; y++) {
        int s = x * k + y;
        eu[e] = s; ev[e] = ((x + 1) % m) * k + y; e++;   /* e1 edge */
        eu[e] = s; ev[e] = x * k + (y + 1) % k; e++;     /* e2 edge */
    }
    /* bit 0: eu->ev (head ev); bit 1: ev->eu (head eu). 0->1 adds 1 at eu, removes 1 at ev */
    for (int j = 0; j < E; j++) delta[j] = ((uint64_t)1 << (3 * eu[j])) - ((uint64_t)1 << (3 * ev[j]));
    Lmask = Hmask = 0;
    for (int s = 0; s < V; s++) { Lmask |= (uint64_t)1 << (3 * s); Hmask |= (uint64_t)4 << (3 * s); }
    for (int c = 0; c < 4096; c++) {
        uint32_t val = 0, p = 1;
        for (int q = 0; q < 4; q++) { val += ((c >> (3 * q)) & 7) * p; p *= 3; }
        tab[c] = val;
    }
    nbins = 1; for (int s = 0; s < V; s++) nbins *= 3;
    if (threads != 2) threads = 1;
    job_t jobs[2];
    pthread_t th[2];
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    for (int t = 0; t < threads; t++) {
        jobs[t].fixbit = t;
        jobs[t].nfree = (threads == 2) ? E - 1 : E;
        jobs[t].hist = calloc(nbins, sizeof(uint32_t));
        if (!jobs[t].hist) { fprintf(stderr, "oom\n"); return 1; }
        pthread_create(&th[t], NULL, run, &jobs[t]);
    }
    uint64_t nvalid = 0;
    for (int t = 0; t < threads; t++) { pthread_join(th[t], NULL); nvalid += jobs[t].nvalid; }
    if (threads == 2) for (uint64_t i = 0; i < nbins; i++) {
        uint64_t s = (uint64_t)jobs[0].hist[i] + jobs[1].hist[i];
        if (s >> 32) { fprintf(stderr, "overflow\n"); return 1; }
        jobs[0].hist[i] = (uint32_t)s;
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    FILE *f = fopen(argv[3], "wb");
    fwrite(jobs[0].hist, sizeof(uint32_t), nbins, f);
    fclose(f);
    printf("m=%d k=%d E=%d orientations=2^%d valid(all d in {1,2,3})=%llu bins=%llu time=%.2fs\n",
           m, k, E, E, (unsigned long long)nvalid, (unsigned long long)nbins,
           (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec));
    return 0;
}
