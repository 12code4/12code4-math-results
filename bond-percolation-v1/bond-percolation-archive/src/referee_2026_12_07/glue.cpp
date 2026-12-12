// Referee re-check 2026-12-07: exact-lower-bound fixed-point gluing of independent random partitions.
// Values are floor-truncated fixed point with M = 126 fractional bits (1.0 = 2^126), so every
// computed value is <= the true value, and the L1 total of (true - computed) is bounded by ERR ulps,
// accumulated as  ERR += (#outcomes of the gadget) + (#multiplications)  per gadget.
// Input job format: see gadgets.py write_job.  Output: binary file of (uint64 code, u128 value)
// where code = 4-bit restricted-growth labels of the boundary in the job's cyclic order, plus a
// text summary line with the error bound.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
static void peak(const char* who){ FILE* f=fopen("/proc/self/status","r"); char l[256]; while(fgets(l,256,f)) if(!strncmp(l,"VmHWM",5)) fprintf(stderr,"%s peak %s",who,l); fclose(f);} 
typedef unsigned __int128 u128;
typedef uint64_t u64;
static const int M = 126;

static inline u128 mulfix(u128 a, u128 b) {
    u64 a0 = (u64)a, a1 = (u64)(a >> 64), b0 = (u64)b, b1 = (u64)(b >> 64);
    u128 p00 = (u128)a0 * b0, p01 = (u128)a0 * b1, p10 = (u128)a1 * b0, p11 = (u128)a1 * b1;
    u128 mid = p01 + p10;              // < 2^127 since a,b < 2^127
    u128 lo = p00 + (mid << 64);
    u128 carry = lo < p00 ? 1 : 0;
    u128 hi = p11 + (mid >> 64) + carry;
    return (hi << (128 - M)) | (lo >> M);
}

struct HMap {
    std::vector<u64> keys; std::vector<u128> vals; u64 mask; size_t n = 0;
    static constexpr u64 EMPTY = ~0ULL;
    explicit HMap(size_t cap) { size_t s = 1; while (s < 2 * cap + 16) s <<= 1; keys.assign(s, EMPTY); vals.assign(s, 0); mask = s - 1; }
    void grow() {
        HMap h(keys.size()); // doubles
        for (size_t i = 0; i < keys.size(); i++) if (keys[i] != EMPTY) h.add(keys[i], vals[i]);
        std::swap(keys, h.keys); std::swap(vals, h.vals); mask = h.mask; n = h.n;
    }
    inline void add(u64 k, u128 v) {
        if (2 * (n + 1) > keys.size()) grow();
        u64 h = (k * 0x9E3779B97F4A7C15ULL) >> 20;
        for (u64 i = h & mask;; i = (i + 1) & mask) {
            if (keys[i] == k) { vals[i] += v; return; }
            if (keys[i] == EMPTY) { keys[i] = k; vals[i] = v; n++; return; }
        }
    }
};

static u128 parsehex(const char* s) { u128 v = 0; for (; *s; s++) { int d; char c = *s; if (c >= '0' && c <= '9') d = c - '0'; else if (c >= 'a' && c <= 'f') d = c - 'a' + 10; else break; v = v * 16 + d; } return v; }

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: glue job out\n"); return 1; }
    FILE* f = fopen(argv[1], "r");
    int nv, nb, ng; if (fscanf(f, "%d %d %d", &nv, &nb, &ng) != 3) return 2;
    std::vector<int> bd(nb); for (auto& x : bd) if (fscanf(f, "%d", &x) != 1) return 2;
    std::vector<std::vector<int>> gt(ng); std::vector<std::vector<std::vector<int>>> glab(ng); std::vector<std::vector<u128>> gq(ng);
    char buf[256];
    for (int g = 0; g < ng; g++) {
        int t, o; if (fscanf(f, "%d %d", &t, &o) != 2) return 2;
        gt[g].resize(t); for (auto& x : gt[g]) if (fscanf(f, "%d", &x) != 1) return 2;
        u128 tot = 0;
        for (int j = 0; j < o; j++) {
            std::vector<int> lab(t); for (auto& x : lab) if (fscanf(f, "%d", &x) != 1) return 2;
            if (fscanf(f, "%255s", buf) != 1) return 2;
            glab[g].push_back(lab); gq[g].push_back(parsehex(buf)); tot += gq[g].back();
        }
        u128 one = (u128)1 << M;
        if (tot > one || one - tot > (u128)o) { fprintf(stderr, "gadget %d mass not 1\n", g); return 3; }
    }
    fclose(f);
    std::vector<int> isb(nv, 0); for (int x : bd) isb[x] = 1;
    std::vector<int> last(nv, -1); for (int g = 0; g < ng; g++) for (int x : gt[g]) last[x] = g;
    for (int x : bd) if (last[x] < 0) { fprintf(stderr, "boundary vertex %d unused\n", x); return 3; }

    std::vector<int> active;                // vertex ids, position = label slot
    HMap* cur = new HMap(16); cur->add(0, (u128)1 << M);
    double err = 0;                          // in ulps (exact enough: counts < 2^53)
    long long mults_total = 0;
    for (int g = 0; g < ng; g++) {
        std::vector<int> ext = active;
        for (int x : gt[g]) if (std::find(ext.begin(), ext.end(), x) == ext.end()) ext.push_back(x);
        if ((int)ext.size() > 16) { fprintf(stderr, "too many active (%zu)\n", ext.size()); return 4; }
        std::vector<int> tpos; for (int x : gt[g]) tpos.push_back(std::find(ext.begin(), ext.end(), x) - ext.begin());
        std::vector<int> keep, nact; for (int i = 0; i < (int)ext.size(); i++) { int x = ext[i]; if (isb[x] || last[x] > g) { keep.push_back(i); nact.push_back(x); } }
        // per outcome: list of (pos_a, pos_b) unions
        int O = glab[g].size();
        std::vector<std::vector<std::pair<int,int>>> un(O);
        for (int o = 0; o < O; o++) { auto& lab = glab[g][o]; for (size_t i = 0; i < lab.size(); i++) for (size_t j = 0; j < i; j++) if (lab[i] == lab[j]) { un[o].push_back({tpos[i], tpos[j]}); break; } }
        HMap* nxt = new HMap(cur->n * 4 + 16);
        int na = active.size(), ne = ext.size();
        long long mults = 0;
        for (size_t s = 0; s < cur->keys.size(); s++) {
            u64 k = cur->keys[s]; if (k == HMap::EMPTY) continue;
            u128 v = cur->vals[s];   // zero-valued states are kept: the key set is the exact support
            int lab0[16];
            int nl = 0; for (int i = 0; i < na; i++) { lab0[i] = (k >> (4 * i)) & 15; if (lab0[i] + 1 > nl) nl = lab0[i] + 1; }
            for (int i = na; i < ne; i++) lab0[i] = nl++;
            for (int o = 0; o < O; o++) {
                int par[32]; for (int i = 0; i < nl; i++) par[i] = i;
                for (auto& pr : un[o]) {
                    int a = lab0[pr.first], b = lab0[pr.second];
                    while (par[a] != a) a = par[a]; while (par[b] != b) b = par[b];
                    if (a != b) par[a] = b;
                }
                int mp[32]; for (int i = 0; i < nl; i++) mp[i] = -1; int c = 0; u64 code = 0;
                for (size_t ii = 0; ii < keep.size(); ii++) { int r = lab0[keep[ii]]; while (par[r] != r) r = par[r]; if (mp[r] < 0) mp[r] = c++; code |= (u64)mp[r] << (4 * ii); }
                nxt->add(code, mulfix(v, gq[g][o])); mults++;
            }
        }
        err += (double)O + (double)mults; mults_total += mults;
        delete cur; cur = nxt; active = nact;
        fprintf(stderr, "gadget %d: terminals %zu outcomes %d active %zu states %zu\n", g, gt[g].size(), O, active.size(), cur->n);
    }
    // reorder to boundary cyclic order
    if ((int)active.size() != nb) { fprintf(stderr, "active != boundary\n"); return 5; }
    std::vector<int> perm(nb); for (int i = 0; i < nb; i++) perm[i] = std::find(active.begin(), active.end(), bd[i]) - active.begin();
    HMap out(cur->n + 16);
    u128 total = 0;
    for (size_t s = 0; s < cur->keys.size(); s++) {
        u64 k = cur->keys[s]; if (k == HMap::EMPTY) continue;
        int mp[16]; for (int i = 0; i < 16; i++) mp[i] = -1; int c = 0; u64 code = 0;
        for (int i = 0; i < nb; i++) { int l = (k >> (4 * perm[i])) & 15; if (mp[l] < 0) mp[l] = c++; code |= (u64)mp[l] << (4 * i); }
        out.add(code, cur->vals[s]); total += cur->vals[s];
    }
    FILE* fo = fopen(argv[2], "wb");
    size_t cnt = 0;
    for (size_t s = 0; s < out.keys.size(); s++) if (out.keys[s] != HMap::EMPTY) { fwrite(&out.keys[s], 8, 1, fo); fwrite(&out.vals[s], 16, 1, fo); cnt++; }
    fclose(fo);
    u128 one = (u128)1 << M; u128 deficit = one - total;
    printf("states %zu  mults %lld  err_bound_ulps %.0f  mass_deficit_ulps %.0f\n", cnt, mults_total, err, (double)deficit);
    peak(argv[0]);
    return 0;
}
