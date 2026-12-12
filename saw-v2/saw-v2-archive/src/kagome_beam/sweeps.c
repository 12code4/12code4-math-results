/* sweeps.c -- diagnostic: rolling-stage closure of a bridges_per strip (keys of only S[0], S[p], S[p+1] held).
 * Sweep k: from the current S[0], generate S[1..P-1] completely and collect the stage-0 targets; repeat until
 * S[0] is closed.  Prints per sweep the new S[0] states and per stage sizes.  Claude, 2026-11-26.
 * Usage: sw LAT HA HB SC SD START W [MAXSWEEPS]                                                     */
#define main bper_main
#include "../bridges_per.c"
#undef main

int main(int argc, char **argv) {
    read_lat(argv[1]);
    HA = atol(argv[2]); HB = atol(argv[3]); SC = atol(argv[4]); SD = atol(argv[5]);
    int ci = atoi(argv[6]), W = atoi(argv[7]), maxsw = argc > 8 ? atoi(argv[8]) : 100;
    Strip *st = strip_build(ci, W);
    int P = st->P;
    Set S0; set_init(&S0);
    u128 k0 = 0;
    for (int j = 0; j < st->F[0].n; j++) {
        const Front *F = &st->F[0];
        int useful = F->sc[j] ? F->rem[j] >= 1 : F->top[j] ? F->rem[j] >= 1 : F->rem[j] >= 2;
        if (!useful) k0 |= (u128)1 << (4 * j);
    }
    set_insert(&S0, k0);
    Out *out = xmalloc(4096 * sizeof(Out));
    double t0 = now();
    for (int sw = 0; sw < maxsw; sw++) {
        uint32_t n0 = S0.n;
        Set A; set_init(&A);
        for (uint32_t i = 0; i < S0.n; i++) set_insert(&A, S0.keys[i]);
        uint64_t tot = S0.n, mx = S0.n;
        printf("sweep %d: |S0|=%u sizes:", sw, n0);
        for (int p = 0; p < P; p++) {
            Set B; set_init(&B);
            int last = p == P - 1;
            for (uint32_t i = 0; i < A.n; i++) {
                int no = gen(st, p, A.keys[i], out);
                for (int t = 0; t < no; t++) if (!out[t].comp) { if (last) set_insert(&S0, out[t].key); else set_insert(&B, out[t].key); }
            }
            set_free(&A);
            if (last) break;
            A = B; tot += A.n; if (A.n > mx) mx = A.n;
            printf(" %u", A.n);
        }
        printf("\n  -> |S0| %u -> %u (+%u); total states %llu maxstage %llu (%.1fs)\n", n0, S0.n, S0.n - n0, (unsigned long long)tot,
               (unsigned long long)mx, now() - t0);
        fflush(stdout);
        if (S0.n == n0) break;
    }
    return 0;
}
