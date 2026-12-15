/* supcert_eig.c -- float nonlinear Perron vector for the Theorem W certificate (supcert.c), hard-core Z^3 push 2026-12-12.
 * Copy of linf_eig.c with two changes (builder A):
 *  (1) numerically stable maximiser  y = 2 mu / (sqrt(mu^2 + z^2) + mu)   [linf_eig.c uses 2 mu (sqrt(mu^2+z^2) - mu)/z^2,
 *      which returns y = 0, i.e. u = L, for a child with z << mu (catastrophic cancellation): a child of (near-)zero
 *      weight then eats the whole budget L, Phi_s is UNDERESTIMATED and the reported CW-upper is too optimistic.
 *      This happens on d14 (35 dead-end states of z ~ 2^-150), not on d12.]
 *  (2) positivity floor: after each update z_s := max(z_s, 2^-FLOOR * max z) on non-root states of positive degree
 *      (Theorem W needs z_s > 0 there; the exact eigenvector is 0 on dead-end states).  At a fixed point
 *      Phi_s(z) <= r z_s still holds for every state, floored or not, so the reported r is still the float CW ratio.
 * Usage: supcert_eig DUMP LAM ITERS [ZIN|-] [ZOUT] [FLOOR=24]  (ZOUT, ZOUT.lmu as for linf_eig)
 * Build: gcc -O3 -fopenmp -o supcert_eig supcert_eig.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
static uint64_t nst, ntr, *rowp; static uint32_t *col; static uint8_t *mul; static int *deg;
static double lam, L; static int floorexp = 24;
static double obj(uint64_t s, const double *z, double lmu, double *Uout) {
    double mu = exp(lmu), U = 0, V = 0;
    for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) {
        double ze = z[col[t]]; if (ze <= 0) continue;
        double y = 2*mu/(sqrt(mu*mu+ze*ze)+mu), u = -log(y);
        if (u > L) { u = L; y = 1/(1+lam); } if (u < 0) { u = 0; y = 1; }
        U += mul[t]*u; V += mul[t]*ze*sqrt(1-y);
    }
    double F = lam*exp(-U); if (Uout) *Uout = U;
    return sqrt(F/(1+F))*V;
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb"); lam = atof(argv[2]); int iters = atoi(argv[3]); L = log1p(lam); if (argc > 6) floorexp = atoi(argv[6]);
    fread(&nst,8,1,f); fread(&ntr,8,1,f); rowp = malloc(8*(nst+1)); col = malloc(4*ntr); mul = malloc(ntr);
    fread(rowp,8,nst+1,f); fread(col,4,ntr,f); fread(mul,1,ntr,f); fclose(f);
    deg = calloc(nst, sizeof(int));
    for (uint64_t s = 0; s < nst; s++) for (uint64_t t = rowp[s]; t < rowp[s+1]; t++) deg[s] += mul[t];
    double *z = malloc(8*nst), *nz = malloc(8*nst), *lmu = malloc(8*nst);
    if (argc > 4 && strcmp(argv[4], "-")) { FILE *g = fopen(argv[4],"rb"); fread(z,8,nst,g); fclose(g); }
    else for (uint64_t s = 0; s < nst; s++) z[s] = (deg[s] > 0 && deg[s] < 6) ? 1.0 : 0.0;
    for (uint64_t s = 0; s < nst; s++) lmu[s] = log(0.05);
    double r = 0;
    for (int it = 0; it < iters; it++) {
        double w = (it < 3) ? 6.0 : 0.7;   /* bracket half-width in log mu */
        double rmax = 0, rmin = 1e300;
        #pragma omp parallel for schedule(dynamic, 4096) reduction(max:rmax) reduction(min:rmin)
        for (long long s = 0; s < (long long)nst; s++) {
            if (deg[s] == 0 || deg[s] >= 6) { nz[s] = 0; continue; }
            double a = lmu[s]-w, b = lmu[s]+w, gr = 0.3819660112501051;
            double x1 = a+gr*(b-a), x2 = b-gr*(b-a), f1 = obj(s,z,x1,0), f2 = obj(s,z,x2,0);
            for (int k = 0; k < 22; k++) {
                if (f1 > f2) { b = x2; x2 = x1; f2 = f1; x1 = a+gr*(b-a); f1 = obj(s,z,x1,0); }
                else { a = x1; x1 = x2; f1 = f2; x2 = b-gr*(b-a); f2 = obj(s,z,x2,0); }
            }
            double best = f1 > f2 ? f1 : f2; lmu[s] = f1 > f2 ? x1 : x2;
            /* edge of bracket: also try the ends */
            double fa = obj(s,z,lmu[s]-w,0), fb = obj(s,z,lmu[s]+w,0);
            if (fa > best) { best = fa; lmu[s] -= w; } if (fb > best) { best = fb; lmu[s] += w; }
            nz[s] = best;
            if (z[s] > 0) { double q = best/z[s]; if (q > rmax) rmax = q; }
            else if (best > 0) rmax = 1e300;
        }
        r = rmax;
        double sc = 1.0/rmax;
        #pragma omp parallel for schedule(static)
        for (long long s = 0; s < (long long)nst; s++) z[s] = 0.5*nz[s]*sc + 0.5*z[s];
        double zm = 0; for (uint64_t s = 0; s < nst; s++) if (z[s] > zm) zm = z[s];
        double fl = ldexp(zm, -floorexp);
        for (uint64_t s = 0; s < nst; s++) if (deg[s] > 0 && deg[s] < 6 && z[s] < fl) z[s] = fl;
        if (it % 10 == 0 || it == iters-1) { printf("it %d CW-upper %.8f\n", it, r); fflush(stdout); }
    }
    if (argc > 5) { FILE *g = fopen(argv[5],"wb"); fwrite(z,8,nst,g); fclose(g);
        char fn[4096]; snprintf(fn, sizeof fn, "%s.lmu", argv[5]); g = fopen(fn,"wb"); fwrite(lmu,8,nst,g); fclose(g); }
    return 0;
}
