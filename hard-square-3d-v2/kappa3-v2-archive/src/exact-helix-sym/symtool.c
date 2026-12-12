/*
 * symtool.c -- test-vector utilities for helixsym (independent checker, 2026-12-07).
 * Same conventions as helixsym.c (masks ranked by increasing value, full index
 * sum d_i P^i, stored tuples d_0 = max at OFF[m] + sum_{i>=1} d_i (m+1)^{i-1}).
 *
 *   symtool mkrand a B c seed kind out    kind: f32n (floats in [1,2), 23-bit mantissa),
 *                                          f32w (floats with exponents 2^0..2^-38),
 *                                          f32h (exponent 2^0, or 2^-38 for 1/16 of the orbits),
 *                                          u64  (integers in [1, 2^30]),
 *                                          f32x (f32n but NOT rotation-invariant: hash of the stored index)
 *                                          Invariant kinds hash the orbit's least full index.
 *                                          0 on invalid tuples.
 *   symtool expand a B c in out elsize     compressed -> full layout (elsize 4 or 8), full[i] = comp[canon(i)]
 *   symtool compress a B c in out elsize   full -> compressed (copies the stored tuples' entries)
 *   symtool symmetrize a B c in out elsize every stored tuple gets the entry of the stored rotation
 *                                          (maximum in front) with the least stored index
 *   symtool cmpw a B c comp.u128 full.u128 compares helixcert's full W with helixsym's compressed W
 *                                          at every full index (through canon), exits 1 on a mismatch
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static int a, B, cc, P, S[200], top;
static uint64_t Pp[24], OFF[200], nst, nfull;
static void die(const char *m) { fprintf(stderr, "ERROR: %s\n", m); exit(2); }
static uint64_t ipow(uint64_t b, int e) { uint64_t r = 1; while (e--) r *= b; return r; }
static void setup(void) {
    P = 0; for (int m = 0; m < (1 << B); m++) if (!(m & (m >> 1))) S[P++] = m;
    top = 1 << (B - 1);
    for (int j = 0; j <= a; j++) Pp[j] = ipow(P, j);
    OFF[0] = 0; for (int m = 0; m < P; m++) OFF[m + 1] = OFF[m] + ipow(m + 1, a - 1);
    nst = OFF[P]; nfull = Pp[a];
}
static int valid(const int *d) {
    for (int i = 0; i < a; i++) if ((S[d[i]] & top) && (S[d[(i + cc) % a]] & 1)) return 0;
    return 1;
}
static uint64_t canon(const int *d) {
    int m = d[0], r = 0;
    for (int i = 1; i < a; i++) if (d[i] > m) { m = d[i]; r = i; }
    uint64_t idx = 0;
    for (int i = a - 1; i >= 1; i--) idx = idx * (m + 1) + d[(i + r) % a];
    return OFF[m] + idx;
}
static void decode(uint64_t idx, int *d) {
    int m = 0; while (OFF[m + 1] <= idx) m++;
    uint64_t q = idx - OFF[m]; d[0] = m;
    for (int i = 1; i < a; i++) { d[i] = (int)(q % (m + 1)); q /= (m + 1); }
}
static void fdigits(uint64_t f, int *d) { for (int i = 0; i < a; i++) { d[i] = (int)(f % P); f /= P; } }
static uint64_t full_of(const int *d) { uint64_t f = 0; for (int i = a - 1; i >= 0; i--) f = f * P + d[i]; return f; }
static uint64_t orbit_min(const int *d) {
    uint64_t best = UINT64_MAX; int e[24];
    for (int r = 0; r < a; r++) { for (int i = 0; i < a; i++) e[i] = d[(i + r) % a]; uint64_t f = full_of(e); if (f < best) best = f; }
    return best;
}
static uint64_t mix(uint64_t x) {   /* splitmix64 finalizer */
    x += 0x9e3779b97f4a7c15ull; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull; x = (x ^ (x >> 27)) * 0x94d049bb133111ebull; return x ^ (x >> 31);
}
static void *rd(const char *fn, uint64_t n, size_t el) {
    FILE *f = fopen(fn, "rb"); if (!f) { perror(fn); exit(2); }
    void *b = malloc(n * el); if (!b) die("oom");
    if (fread(b, el, n, f) != n) die("short file");
    char c; if (fread(&c, 1, 1, f) == 1) die("long file");
    fclose(f); return b;
}
static void wr(const char *fn, const void *b, uint64_t n, size_t el) {
    FILE *f = fopen(fn, "wb"); if (!f || fwrite(b, el, n, f) != n) die("write"); fclose(f);
}
int main(int argc, char **argv) {
    if (argc < 6) die("see source for usage");
    const char *mode = argv[1];
    a = atoi(argv[2]); B = atoi(argv[3]); cc = ((atoi(argv[4]) % a) + a) % a;
    setup();
    if (!strcmp(mode, "mkrand")) {
        uint64_t seed = strtoull(argv[5], 0, 10); const char *kind = argv[6]; const char *out = argv[7];
        int is64 = !strcmp(kind, "u64");
        void *buf = malloc(nst * (is64 ? 8 : 4));
        for (uint64_t i = 0; i < nst; i++) {
            int d[24]; decode(i, d);
            uint64_t h = mix((strcmp(kind, "f32x") ? orbit_min(d) : i) ^ mix(seed));
            if (!valid(d)) { if (is64) ((uint64_t *)buf)[i] = 0; else ((float *)buf)[i] = 0.0f; continue; }
            if (is64) ((uint64_t *)buf)[i] = 1 + (h % (1ull << 30));
            else if (!strcmp(kind, "f32w") || !strcmp(kind, "f32h")) {
                uint32_t mant = (uint32_t)(h & 0x7fffff), ex = 127 - (uint32_t)((h >> 32) % 39);
                if (!strcmp(kind, "f32h")) ex = ((h >> 32) % 16) ? 127 : 127 - 38;   /* mostly large: wide Y storage */
                uint32_t bits = (ex << 23) | mant; float f; memcpy(&f, &bits, 4); ((float *)buf)[i] = f;
            } else {
                uint32_t bits = (127u << 23) | (uint32_t)(h & 0x7fffff); float f; memcpy(&f, &bits, 4); ((float *)buf)[i] = f;
            }
        }
        wr(out, buf, nst, is64 ? 8 : 4);
        return 0;
    }
    if (!strcmp(mode, "expand") || !strcmp(mode, "compress")) {
        int el = atoi(argv[7]);
        if (el != 4 && el != 8) die("elsize");
        if (!strcmp(mode, "expand")) {
            char *in = rd(argv[5], nst, el), *out = malloc(nfull * el);
            for (uint64_t f = 0; f < nfull; f++) { int d[24]; fdigits(f, d); memcpy(out + f * el, in + canon(d) * el, el); }
            wr(argv[6], out, nfull, el);
        } else {
            char *in = rd(argv[5], nfull, el), *out = malloc(nst * el);
            for (uint64_t i = 0; i < nst; i++) { int d[24]; decode(i, d); memcpy(out + i * el, in + full_of(d) * el, el); }
            wr(argv[6], out, nst, el);
        }
        return 0;
    }
    if (!strcmp(mode, "symmetrize")) {
        int el = atoi(argv[7]); if (el != 4 && el != 8) die("elsize");
        char *in = rd(argv[5], nst, el), *out = malloc(nst * el); uint64_t changed = 0;
        for (uint64_t i = 0; i < nst; i++) {
            int d[24], e[24]; decode(i, d); uint64_t best = i;
            for (int r = 1; r < a; r++) if (d[r] == d[0]) {
                for (int k = 0; k < a; k++) e[k] = d[(k + r) % a];
                uint64_t j = 0; for (int k = a - 1; k >= 1; k--) j = j * (d[0] + 1) + e[k];
                j += OFF[d[0]]; if (j < best) best = j;
            }
            memcpy(out + i * el, in + best * el, el); changed += memcmp(in + i * el, in + best * el, el) != 0;
        }
        fprintf(stderr, "symmetrize: %llu of %llu stored entries changed\n", (unsigned long long)changed, (unsigned long long)nst);
        wr(argv[6], out, nst, el);
        return 0;
    }
    if (!strcmp(mode, "cmpw")) {
        u128 *wc = rd(argv[5], nst, 16), *wf = rd(argv[6], nfull, 16);
        uint64_t bad = 0, nz = 0;
        for (uint64_t f = 0; f < nfull; f++) {
            int d[24]; fdigits(f, d);
            if (wf[f] != wc[canon(d)]) { if (!bad) fprintf(stderr, "first mismatch at full index %llu\n", (unsigned long long)f); bad++; }
            nz += wf[f] != 0;
        }
        printf("cmpw: %llu full entries (%llu nonzero), %llu mismatches\n", (unsigned long long)nfull, (unsigned long long)nz, (unsigned long long)bad);
        return bad ? 1 : 0;
    }
    die("unknown mode");
}
