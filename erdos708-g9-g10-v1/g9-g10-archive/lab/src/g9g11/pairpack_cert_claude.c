/* pairpack_cert_claude.c -- shared-prime packing certificate for Erdos #708 window covers (g(9) middle band).
 * Claude, 2026-12-14 (Entry 284).  The packing rule was found independently by Gemini (PC session, Entry 283-PC-d);
 * the pairing of band primes follows the idea of Schubr's Lemma 6 / Hu's pairing (Zenodo 24767581), with our
 * own per-M capacities floor(M/d).
 *
 *   gcc -O2 -o pairpack pairpack_cert_claude.c -lm
 *   ./pairpack [NODECAP [TMUL [T]]] < sets      (lines "a1 ... an" or "L M a1 ... an"; defaults 2000000 1 12)
 *
 * Output per set:  "OK M=<M> nodes=<n> slots: d_1 ... d_k  set: a_1 ... a_n"  or  "NO M=<M> ... set: ...".
 * An OK line is a certificate that h(A, I) <= k <= T for EVERY window I of M = max A consecutive integers.
 * It is re-checked by verify_pairpack_claude.py, which recomputes both conditions below from the set and the d_j.
 *
 * Certificate: slot moduli d_1..d_k (k <= T), each 1 < d_j <= M, with
 *  (C) cover:  sum_j v_l(d_j) >= v_l(prod A) for every prime l;
 *  (P) peeling: the slots can be ordered so that every slot j satisfies
 *        floor(M/d_j) > m_j + sum_{t'} min(m_{j,t'}, ceil(M/lcm(d_j, d_t'))),
 *      where, among the slots before j, m_j is the number with the same modulus as j, and for each other modulus
 *      d_t' with gcd(d_t', d_j) > 1, m_{j,t'} is the number of slots with modulus d_t' (ceil(M/L) is taken as 1
 *      when L >= M).
 * Proof that (C)+(P) give h(A,I) <= k.  Fix a window I of M consecutive integers.  Let C_j be the multiples of d_j
 * in I, so |C_j| >= floor(M/d_j).  Choose x_j in C_j in the order of (P), avoiding every x_{j'} (j' < j) with
 * gcd(d_j, d_{j'}) > 1.  Such an x_{j'} lies in C_j only if d_j and d_{j'} both divide it: for d_{j'} = d_j that is
 * at most m_j points, and for each other modulus d_t' at most min(m_{j,t'}, |C_j cap C_t'|) points, and
 * |C_j cap C_t'| <= ceil(M/lcm) because the multiples of lcm(d_j,d_t') in M consecutive integers number at most
 * ceil(M/lcm).  So by (P) a free choice exists.  Let B = {x_j}.  Slots placed on one point x have pairwise coprime
 * moduli, hence their product divides x; so prod_j d_j divides prod_{x in B} x, and by (C) prod A | prod B.
 * B is a subset of I with |B| <= k.  Hence h(A, I) <= k.
 *
 * The search below only FINDS such moduli (slots: a band prime p, p^2, or a pair pq of band primes, times a
 * smooth t; and pure smooth slots t = 2^a 3^b 5^c 7^d); it is a heuristic with a node cap.  A NO line proves nothing
 * and the set goes to the exact checker hbox9k.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define T 12
#define MAXU 4000
typedef long long ll;
static int M;
static int nb, bp[16], bdem[16];       /* big primes (>7) and demand */
static int sdem[4]; static const int SP[4]={2,3,5,7};
typedef struct { ll d; int cnt; unsigned char vb[16]; unsigned char vs[4]; } Unit;
static Unit U[MAXU]; static int nu, nlarge;
static ll gcdll(ll a, ll b){ while(b){ ll t=a%b; a=b; b=t;} return a; }
/* current slots */
static int sl[T+1], ns;           /* unit index per slot */
static int ty[T+1], tm[T+1], nt;  /* distinct types and multiplicity */
static ll nodes, node_cap; static int tmul=1; static int TT=T;
static int conflict(int a, int b){ return gcdll(U[a].d, U[b].d) > 1; }
static ll ovc(int a, int b){ ll x=U[a].d, y=U[b].d; ll l=x/gcdll(x,y)*y; return l>=(ll)M ? 1 : (M+l-1)/l; }
static int hall_full(void){
    /* Peeling with type-aware blocking: slot j (type t) placed after the other alive slots is blocked on
       at most  (#other alive slots of type t) + sum over other conflicting types t' of
       min(#alive slots of type t', ceil(M/lcm(d_t,d_t')))  points of C_j. */
    int k=ns, alive[T+1]; for(int i=0;i<k;i++) alive[i]=1;
    for(int left=k; left>0; left--){
        int pick=-1;
        for(int i=0;i<k && pick<0;i++) if(alive[i]){
            ll bl=0; int seen[T+1]; int nseen=0;
            for(int j=0;j<k;j++) if(j!=i && alive[j]){
                if(sl[j]==sl[i]) { bl++; continue; }
                if(!conflict(sl[i],sl[j])) continue;
                int dup=0; for(int z=0;z<nseen;z++) if(seen[z]==sl[j]) dup=1;
                if(dup) continue; seen[nseen++]=sl[j];
                int mj=0; for(int z=0;z<k;z++) if(alive[z] && sl[z]==sl[j]) mj++;
                ll o=ovc(sl[i],sl[j]); bl += (mj<o? mj:o);
            }
            if(U[sl[i]].cnt > bl) pick=i;
        }
        if(pick<0) return 0;
        alive[pick]=0;
    }
    return 1;
}
static int add_slot(int u){
    int i; for(i=0;i<nt;i++) if(ty[i]==u) break;
    if(i==nt){ ty[nt]=u; tm[nt]=1; nt++; } else tm[i]++;
    sl[ns++]=u;
    return hall_full();
}
static void rem_slot(int u){
    ns--; int i; for(i=0;i<nt;i++) if(ty[i]==u) break;
    if(--tm[i]==0){ ty[i]=ty[nt-1]; tm[i]=tm[nt-1]; nt--; }
}
static int rb[16], rs[4];
static int minfree(void){ /* lower bound on slots for remaining small demand */
    double lg=0; for(int i=0;i<4;i++) if(rs[i]>0) lg+=rs[i]*__builtin_log((double)SP[i]);
    if(lg<=0) return 0; int f=(int)(lg/__builtin_log((double)M)); if(f*__builtin_log((double)M)<lg-1e-9) f++; return f;
}
static int found; static ll solv[T+1]; static int nsol;
static void dfs(int start, int pfirst){
    if(found) return;
    nodes++; if(node_cap && nodes>node_cap) return;
    int R=0, first=-1; for(int i=0;i<nb;i++) if(rb[i]>0){ R+=rb[i]; if(first<0) first=i; }
    int smallleft=0; for(int i=0;i<4;i++) if(rs[i]>0) smallleft=1;
    if(R==0 && !smallleft){ found=1; nsol=ns; for(int i=0;i<ns;i++) solv[i]=U[sl[i]].d; return; }
    int lb=(R+1)/2 + minfree();
    if(R>0 && first!=pfirst) start=0;
    if(R==0 && pfirst>=0) start=nlarge;
    if(ns+lb>TT) return;
    for(int u=start;u<nu && !found;u++){
        Unit *x=&U[u];
        if(R>0){ if(u>=nlarge) break; if(!x->vb[first]) continue; }
        else if(u<nlarge) continue;
        /* usefulness: no waste on primes already covered for big part */
        int useful=0, waste=0;
        for(int i=0;i<nb;i++) if(x->vb[i]){ if(rb[i]>0) useful=1; else waste=1; }
        for(int i=0;i<4;i++) if(x->vs[i]){ if(rs[i]>0) useful=1; }
        if(!useful||waste) continue;
        for(int i=0;i<4;i++) if(x->vs[i]>0 && rs[i]<=0) { useful=0; break; }  /* small exps must be needed */
        if(!useful) continue;
        if(add_slot(u)){
            for(int i=0;i<nb;i++) rb[i]-=x->vb[i]; for(int i=0;i<4;i++) rs[i]-=x->vs[i];
            dfs(u, R>0?first:-1);
            for(int i=0;i<nb;i++) rb[i]+=x->vb[i]; for(int i=0;i<4;i++) rs[i]+=x->vs[i];
        }
        rem_slot(u);
    }
}
static int cmpu(const void *a, const void *b){ const Unit *x=a,*y=b; return (x->cnt<y->cnt)-(x->cnt>y->cnt); }
int main(int argc,char**argv){
    node_cap = argc>1 ? atoll(argv[1]) : 2000000; if(argc>2) tmul=atoi(argv[2]); if(argc>3) TT=atoi(argv[3]); if(TT>T||TT<1){ fprintf(stderr,"T must be 1..%d\n",T); return 1; }
    char line[4096]; int nok=0,nno=0;
    while(fgets(line,sizeof line,stdin)){
        char *p=line; if(*p=='L') p++; else if(*p=='#'||*p=='\n') continue;
        ll a[32]; int n=0; char *e; ll LM=-1;
        if(line[0]=='L'){ LM=strtol(p,&e,10); p=e; }
        for(;;){ ll v=strtoll(p,&e,10); if(e==p) break; if(n>=32) { n=-1; break; } a[n++]=v; p=e; }
        if(n==0) continue;
        M=0; for(int i=0;i<n;i++) if(a[i]>M) M=(int)a[i];
        /* referee fix R1 (2026-12-14): a leaf line "L M a1..an" must have max = M; a truncated line (killed run)
           otherwise yields a certificate for a set that is not a leaf.  Such lines are reported, never certified. */
        if(n<0 || (LM>=0 && LM!=M)){ printf("ERR malformed line: %s", line); nno++; continue; }
        nb=0; memset(sdem,0,sizeof sdem);
        for(int i=0;i<n;i++){ ll v=a[i];
            for(int s=0;s<4;s++) while(v%SP[s]==0){ v/=SP[s]; sdem[s]++; }
            for(ll q=11;q*q<=v;q+=2) while(v%q==0){ int j; for(j=0;j<nb;j++) if(bp[j]==q) break; if(j==nb){ if(nb>=16){ fprintf(stderr,"too many band primes\n"); exit(2);} bp[nb]=(int)q;bdem[nb]=0;nb++;} bdem[j]++; v/=q; }
            if(v>1){ int j; for(j=0;j<nb;j++) if(bp[j]==v) break; if(j==nb){ if(nb>=16){ fprintf(stderr,"too many band primes\n"); exit(2);} bp[nb]=(int)v;bdem[nb]=0;nb++;} bdem[j]++; }
        }
        /* units: large part in {p, p^2, pq} times smooth t (exponents capped by small demand) */
        nu=0;
        ll lp[400]; unsigned char lv[400][16]; int nl=0;
        for(int i=0;i<nb;i++){
            memset(lv[nl],0,16); lp[nl]=bp[i]; lv[nl][i]=1; nl++;
            if((ll)bp[i]*bp[i]<=M && bdem[i]>=2){ memset(lv[nl],0,16); lp[nl]=(ll)bp[i]*bp[i]; lv[nl][i]=2; nl++; }
            for(int j=i+1;j<nb;j++) if((ll)bp[i]*bp[j]<=M){ memset(lv[nl],0,16); lp[nl]=(ll)bp[i]*bp[j]; lv[nl][i]=1; lv[nl][j]=1; nl++; }
        }
        for(int z=0;z<nl;z++){
            for(int e2=0;e2<=sdem[0];e2++) for(int e3=0;e3<=sdem[1];e3++) for(int e5=0;e5<=sdem[2];e5++) for(int e7=0;e7<=sdem[3];e7++){
                ll d=lp[z]; int ok=1; int ee[4]={e2,e3,e5,e7};
                for(int s=0;s<4&&ok;s++) for(int r=0;r<ee[s];r++){ d*=SP[s]; if(d>M){ok=0;break;} }
                if(!ok || nu>=MAXU) continue;
                if(!tmul && (e2|e3|e5|e7)) continue;
                U[nu].d=d; U[nu].cnt=(int)(M/d); memcpy(U[nu].vb,lv[z],16); for(int s=0;s<4;s++) U[nu].vs[s]=ee[s]; nu++;
            }
        }
        nlarge=nu;
        for(int e2=0;e2<=sdem[0];e2++) for(int e3=0;e3<=sdem[1];e3++) for(int e5=0;e5<=sdem[2];e5++) for(int e7=0;e7<=sdem[3];e7++){
            if(!(e2|e3|e5|e7)) continue;
            ll d=1; int ok=1; int ee[4]={e2,e3,e5,e7};
            for(int s=0;s<4&&ok;s++) for(int r=0;r<ee[s];r++){ d*=SP[s]; if(d>M){ok=0;break;} }
            if(!ok||nu>=MAXU) continue;
            U[nu].d=d; U[nu].cnt=(int)(M/d); memset(U[nu].vb,0,16); for(int s=0;s<4;s++) U[nu].vs[s]=ee[s]; nu++;
        }
        qsort(U,nlarge,sizeof(Unit),cmpu); qsort(U+nlarge,nu-nlarge,sizeof(Unit),cmpu);
        /* small units: prefer larger t (fewer slots) -> sort by cnt ascending */
        for(int i=nlarge,j=nu-1;i<j;i++,j--){ Unit t=U[i]; U[i]=U[j]; U[j]=t; }
        for(int i=0;i<nb;i++) rb[i]=bdem[i]; for(int s=0;s<4;s++) rs[s]=sdem[s];
        ns=nt=0; found=0; nodes=0;
        dfs(0,-2);
        if(found){ nok++; printf("OK M=%d nodes=%lld slots:",M,nodes); for(int i=0;i<nsol;i++) printf(" %lld",solv[i]); printf(" set:"); for(int i=0;i<n;i++) printf(" %lld",a[i]); printf("\n"); }
        else { nno++; printf("NO M=%d nodes=%lld%s set:",M,nodes,(node_cap&&nodes>node_cap)?" (cap)":""); for(int i=0;i<n;i++) printf(" %lld",a[i]); printf("\n"); }
        fflush(stdout);
    }
    fprintf(stderr,"total OK %d NO %d\n",nok,nno);
}
