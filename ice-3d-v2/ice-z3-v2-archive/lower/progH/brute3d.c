// Brute-force count of ice-rule orientations (every vertex in-degree exactly 3) of a graph
// with ordinary edges (u,v) and dangling half-edges (u,-1) whose orientation is free.
// Input on stdin: V E, then E lines "u v" (v=-1 for dangling). Plain backtracking with pruning.
// Build: gcc -O2 -o brute3d brute3d.c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static int V, E, *eu, *ev, *indeg, *rem;
static uint64_t count;
static int ok(int x) { return indeg[x] <= 3 && indeg[x] + rem[x] >= 3; }
static void rec(int e) {
    if (e == E) { count++; return; }
    int u = eu[e], v = ev[e];
    rem[u]--; if (v >= 0) rem[v]--;
    // orientation 1: into u
    indeg[u]++;
    if (ok(u) && (v < 0 || ok(v))) rec(e + 1);
    indeg[u]--;
    // orientation 2: into v (or out of u for a dangling edge)
    if (v >= 0) indeg[v]++;
    if (ok(u) && (v < 0 || ok(v))) rec(e + 1);
    if (v >= 0) indeg[v]--;
    rem[u]++; if (v >= 0) rem[v]++;
}
int main(void) {
    if (scanf("%d %d", &V, &E) != 2) return 1;
    eu = malloc(E * sizeof(int)); ev = malloc(E * sizeof(int));
    indeg = calloc(V, sizeof(int)); rem = calloc(V, sizeof(int));
    for (int i = 0; i < E; i++) {
        if (scanf("%d %d", &eu[i], &ev[i]) != 2) return 1;
        rem[eu[i]]++; if (ev[i] >= 0) rem[ev[i]]++;
    }
    for (int x = 0; x < V; x++) if (rem[x] != 6) { fprintf(stderr, "vertex %d has degree %d\n", x, rem[x]); return 1; }
    rec(0);
    printf("%llu\n", (unsigned long long)count);
    return 0;
}
