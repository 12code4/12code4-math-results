// Referee re-check 2026-12-07: stochastic-domination certificate on NC(n), written from the draft's
// Lemma (integer certificate).  Reads two glue.cpp outputs P (lattice) and Q (reference), their L1
// error bounds (ulps of 2^-126), the direction and K; builds NC(n) and its merge (cover) arcs, sets
//   lower:  W_x = floor( (Qc_x - Pc_x - errP) / 2^(126-K) )   <= 2^K (Q_x - P_x)
//   upper:  W_x = floor( (Pc_x - Qc_x - errQ) / 2^(126-K) )   <= 2^K (P_x - Q_x)
// and runs Dinic max-flow source -> {W<0} -> cover arcs (inf, finer->coarser) -> {W>0} -> sink.
// If the source is saturated, the flow is re-checked independently (net inflow <= W_x, f >= 0).
// If not, the source side R of the min cut is an up-set; we print a rigorous UPPER bound on w(R)
// (lower: sum_R (Qc-Pc) + errQ ; upper: sum_R (Pc-Qc) + errP), which must be < 0 for a failed control.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <chrono>
static void peak(const char* who){ FILE* f=fopen("/proc/self/status","r"); char l[256]; while(fgets(l,256,f)) if(!strncmp(l,"VmHWM",5)) fprintf(stderr,"%s peak %s",who,l); fclose(f);} 
#include <unordered_map>
typedef __int128 i128; typedef unsigned __int128 u128; typedef uint64_t u64;
static const int M = 126;
static int n;

static bool is_nc(const int* lab) {
    int last[16]; for (int i = 0; i < 16; i++) last[i] = -1;
    for (int i = 0; i < n; i++) last[lab[i]] = i;
    int st[16], sp = 0; bool on[16] = {false};
    for (int i = 0; i < n; i++) {
        int x = lab[i];
        if (on[x]) { while (st[sp - 1] != x) { int t = st[--sp]; if (last[t] > i) return false; on[t] = false; } }
        else { st[sp++] = x; on[x] = true; }
        if (last[x] == i) { sp--; on[x] = false; /* x is top */ }
    }
    return true;
}
static u64 encode(const int* lab) { int mp[16]; for (int i = 0; i < 16; i++) mp[i] = -1; int c = 0; u64 code = 0; for (int i = 0; i < n; i++) { if (mp[lab[i]] < 0) mp[lab[i]] = c++; code |= (u64)mp[lab[i]] << (4 * i); } return code; }
static std::vector<u64> ncs;
static void gen(int pos, int* lab, int nl, std::vector<int> st) {
    if (pos == n) { ncs.push_back(encode(lab)); return; }
    // new label: pushed on the stack of open labels
    lab[pos] = nl; { std::vector<int> s2 = st; s2.push_back(nl); gen(pos + 1, lab, nl + 1, s2); }
    // reuse a label on the stack: every label above it is closed for good
    for (int d = (int)st.size() - 1; d >= 0; d--) { lab[pos] = st[d]; std::vector<int> s2(st.begin(), st.begin() + d + 1); gen(pos + 1, lab, nl, s2); }
}
static std::vector<std::pair<u64, u128>> readlaw(const char* fn) {
    std::vector<std::pair<u64, u128>> v; FILE* f = fopen(fn, "rb"); u64 k; u128 x;
    while (fread(&k, 8, 1, f) == 1) { if (fread(&x, 16, 1, f) != 1) break; v.push_back({k, x}); }
    fclose(f); return v;
}
static double d128(i128 x) { return (double)x; }

// ---------------- Dinic
static int N, S, T;
static std::vector<long long> head; static std::vector<int> to, rv; static std::vector<i128> cap;
static std::vector<int> level, it;
static const i128 INF = (i128)1 << 125;
static bool bfs() {
    std::fill(level.begin(), level.end(), -1); std::vector<int> q; q.reserve(N); q.push_back(S); level[S] = 0;
    for (size_t h = 0; h < q.size(); h++) { int u = q[h]; for (long long e = head[u]; e < head[u + 1]; e++) if (cap[e] > 0 && level[to[e]] < 0) { level[to[e]] = level[u] + 1; q.push_back(to[e]); } }
    return level[T] >= 0;
}
static std::vector<long long> itp;
static i128 dfs(int u, i128 f) {
    if (u == T) return f;
    for (long long& e = itp[u]; e < head[u + 1]; e++) {
        int v = to[e];
        if (cap[e] > 0 && level[v] == level[u] + 1) {
            i128 d = dfs(v, f < cap[e] ? f : cap[e]);
            if (d > 0) { cap[e] -= d; cap[rv[e]] += d; return d; }
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 9) { fprintf(stderr, "usage: flow n P.bin errP Q.bin errQ lower|upper K tag\n"); return 1; }
    n = atoi(argv[1]); auto P = readlaw(argv[2]); double errP = atof(argv[3]); auto Q = readlaw(argv[4]); double errQ = atof(argv[5]);
    bool lower = !strcmp(argv[6], "lower"); int K = atoi(argv[7]); const char* tag = argv[8];
    int lab[16];
    gen(0, lab, 0, std::vector<int>());
    std::sort(ncs.begin(), ncs.end());
    size_t NN = ncs.size();
    auto idx = [&](u64 c) -> long long { auto p = std::lower_bound(ncs.begin(), ncs.end(), c); if (p == ncs.end() || *p != c) return -1; return p - ncs.begin(); };
    // laws onto NC index
    std::vector<i128> Pc(NN, 0), Qc(NN, 0); size_t realised = 0; std::vector<char> seen(NN, 0);
    for (auto& kv : P) { long long i = idx(kv.first); if (i < 0) { fprintf(stderr, "P has a crossing partition\n"); return 3; } Pc[i] += (i128)kv.second; if (!seen[i]) { seen[i] = 1; realised++; } }
    size_t realisedP = realised;
    for (auto& kv : Q) { long long i = idx(kv.first); if (i < 0) { fprintf(stderr, "Q has a crossing partition\n"); return 3; } Qc[i] += (i128)kv.second; if (!seen[i]) { seen[i] = 1; realised++; } }
    // covers
    std::vector<std::pair<int,int>> arcs; arcs.reserve(NN * 12);
    for (size_t i = 0; i < NN; i++) {
        int l[16], nb = 0; for (int j = 0; j < n; j++) { l[j] = (ncs[i] >> (4 * j)) & 15; if (l[j] + 1 > nb) nb = l[j] + 1; }
        for (int a = 0; a < nb; a++) for (int b = a + 1; b < nb; b++) {
            int m[16]; for (int j = 0; j < n; j++) m[j] = (l[j] == b) ? a : l[j];
            if (!is_nc(m)) continue;
            long long t = idx(encode(m)); if (t < 0) { fprintf(stderr, "merge lookup failed\n"); return 4; }
            arcs.push_back({(int)i, (int)t});
        }
    }
    printf("[%s] n=%d |NC|=%zu covers=%zu realised: P %zu, P or Q %zu\n", tag, n, NN, arcs.size(), realisedP, realised);
    // W
    int sh = M - K;
    std::vector<i128> W(NN);
    i128 eP = (i128)(errP + 2), eQ = (i128)(errQ + 2);
    for (size_t i = 0; i < NN; i++) {
        i128 num = lower ? (Qc[i] - Pc[i] - eP) : (Pc[i] - Qc[i] - eQ);
        if (!seen[i]) num = 0;                       // both laws exactly zero there (true values >= computed >= 0 and both computed 0... see note)
        i128 q = num >> sh;                           // arithmetic shift = floor for gcc
        W[i] = q;
    }
    // NOTE on !seen: a partition never produced by the gluing has computed value 0, but its true value
    // could be positive only if some state was dropped; gluing never drops a state (all values are added,
    // including those that truncate to 0), so unseen means exactly-zero true probability in both laws.
    int root = (int)idx(0);  // all-separate partition code? labels 0,1,2,... -> compute
    { int z[16]; for (int j = 0; j < n; j++) z[j] = j; root = (int)idx(encode(z)); }
    N = NN + 2; S = NN; T = NN + 1;
    std::vector<long long> deg(N + 1, 0);
    i128 deficit = 0, surplus = 0; long long nsrc = 0, nsnk = 0;
    for (size_t i = 0; i < NN; i++) { if ((int)i == root) continue; if (W[i] < 0) { deg[S]++; deg[i]++; deficit += -W[i]; nsrc++; } else if (W[i] > 0) { deg[i]++; deg[T]++; surplus += W[i]; nsnk++; } }
    for (auto& a : arcs) { deg[a.first]++; deg[a.second]++; }
    head.assign(N + 1, 0); for (int u = 0; u < N; u++) head[u + 1] = head[u] + deg[u];
    long long E = head[N]; to.assign(E, 0); rv.assign(E, 0); cap.assign(E, 0);
    std::vector<long long> pos(head.begin(), head.end() - 1);
    auto add = [&](int u, int v, i128 c) { long long a = pos[u]++, b = pos[v]++; to[a] = v; cap[a] = c; rv[a] = b; to[b] = u; cap[b] = 0; rv[b] = a; };
    for (size_t i = 0; i < NN; i++) { if ((int)i == root) continue; if (W[i] < 0) add(S, i, -W[i]); else if (W[i] > 0) add(i, T, W[i]); }
    for (auto& a : arcs) add(a.first, a.second, INF);
    std::vector<std::pair<int,int>>().swap(arcs);
    level.assign(N, -1); itp.assign(N, 0);
    i128 flow = 0; int phases = 0;
    while (bfs()) { phases++; for (int u = 0; u < N; u++) itp[u] = head[u]; i128 f; while ((f = dfs(S, INF)) > 0) flow += f; }
    printf("[%s] direction %s K=%d: nodes with W<0: %lld, W>0: %lld; deficit %.6e, surplus %.6e (units 2^-K); maxflow %.6e; phases %d\n",
           tag, lower ? "lower" : "upper", K, nsrc, nsnk, d128(deficit), d128(surplus), d128(flow), phases);
    if (flow == deficit) {
        // independent re-check of the flow: f(arc) = residual of the reverse arc on cover arcs
        std::vector<i128> net(NN, 0); bool ok = true;
        for (int u = 0; u < (int)NN; u++) for (long long e = head[u]; e < head[u + 1]; e++) {
            int v = to[e]; if (v >= (int)NN) continue;
            if (cap[e] >= INF / 2) { i128 fl = INF - cap[e]; if (fl < 0) ok = false; net[v] += fl; net[u] -= fl; }   // forward cover arc u->v
        }
        long long viol = 0;
        for (size_t i = 0; i < NN; i++) if ((int)i != root && net[i] > W[i]) viol++;
        printf("[%s] RESULT: VERIFIED (source saturated); flow re-check: nonneg %s, constraint violations %lld\n", tag, ok ? "yes" : "NO", viol);
    } else {
        // min cut: R = residual-reachable from S; an up-set
        std::vector<char> inR(N, 0); std::vector<int> q{S}; inR[S] = 1;
        for (size_t h = 0; h < q.size(); h++) { int u = q[h]; for (long long e = head[u]; e < head[u + 1]; e++) if (cap[e] > 0 && !inR[to[e]]) { inR[to[e]] = 1; q.push_back(to[e]); } }
        i128 sumW = 0, ub = 0; long long sz = 0; bool upset = true;
        for (size_t i = 0; i < NN; i++) if (inR[i]) { sz++; sumW += W[i]; ub += lower ? (Qc[i] - Pc[i]) : (Pc[i] - Qc[i]); }
        // up-set check over all merge arcs
        for (int u = 0; u < (int)NN; u++) if (inR[u]) for (long long e = head[u]; e < head[u + 1]; e++) { int v = to[e]; if (v < (int)NN && cap[e] >= INF / 2 && !inR[v]) upset = false; }
        ub += lower ? eQ : eP;
        printf("[%s] RESULT: NOT VERIFIED; min-cut up-set |U|=%lld (up-set: %s), sum_U W = %.6e * 2^-K, rigorous upper bound w(U) <= %.6e\n",
               tag, sz, upset ? "yes" : "NO", d128(sumW), d128(ub) / (double)((u128)1 << 63) / (double)((u128)1 << 63));
    }
    peak(argv[0]);
    return 0;
}
