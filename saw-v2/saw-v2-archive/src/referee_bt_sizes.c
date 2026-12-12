/* referee_bt_sizes.c -- prints bridges_tm.c's state-set sizes |V_c| for every kink position c,
 * for comparison with referee_bridges.c (Opus referee, 2026-10-15).  bridges_tm.c is included
 * UNMODIFIED; only its main() is renamed away.
 * Build: gcc -O2 -fopenmp -frounding-math -o bts referee_bt_sizes.c -lm      Usage: bts LMAX */
#define main bridges_tm_main_unused
#include "bridges_tm.c"
#undef main

int main(int argc, char **argv) {
    int LMAX = argc > 1 ? atoi(argv[1]) : 13;
    for (int l = 2; l <= LMAX; l++) {
        TM *tm = tm_build(l);
        printf("BTSIZES %d", l);
        for (int c = 0; c < l; c++) printf(" %u", tm->size[c]);
        printf("   # nnz %llu build %.1fs\n", (unsigned long long)tm->nnz, tm->secs);
        fflush(stdout);
        tm_free(tm);
    }
    return 0;
}
