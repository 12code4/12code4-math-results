/* coinc_cert_claude.c (Claude, 2026-12-14, Entry 286) -- Lemma C ("case split on coinciding points") certificate for h(A, I) <= T in every window.
   Statement and proof: notes/coincidence-certificate-claude-2026-12-14.md.  Strategy (for any window I of M = max A consecutive
   integers): keep a list of chosen points x, each with a modulus D_x | x, and a list of pending moduli d <= M whose
   product (with the D_x) covers prod A.  Take the pending d with the fewest guaranteed multiples (floor(M/d), ties:
   larger d first).
     - If some multiple of d in I is not a chosen point, choose it (new point, D = d).
     - Otherwise every multiple of d in I (at least floor(M/d) of them) is a chosen point; that is only possible if
       sum over point types D of min(#points of type D, kappa(lcm(D, d))) >= floor(M/d).  Then the strategy picks one
       such point x (any of them, its type is not known in advance) and either merges d into x (D_x := lcm(D_x, d),
       the primes of gcd(D_x, d) go back to the pending list as loose prime pieces, possibly regrouped) or splits d
       into its prime factors (pending), whichever is better.
   The program evaluates this game exactly over abstract states (multiset of point types, pending list, points used),
   the adversary choosing the type of the met point, and prints OK if every branch ends with <= T points.  Cycles in
   the strategy count as failure.  Memo keys are 128-bit hashes of the exact state.
   Usage: ./coinc_cert [T] [STATECAP] [NREQ] < sets (one set per line, or "L M a1..an" lines; NREQ numbers per line,
   default 9, 0 = any)   Output: OK/NO/ERR lines. Input checks and the pend[] bound check: referee 286-R fixes C1, C3. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXP 16
#define MAXPL 24
#define MAXPD 48
typedef unsigned char u8; typedef uint64_t u64;
static int M, T, np, P[MAXP];
static long long STATECAP = 16000000; static long long nstates;
typedef struct { int n; u8 D[MAXPL][MAXP]; int k; int pend[MAXPD]; int used; } St;
static void vec(long long v, u8 *e){ memset(e,0,MAXP); for(int i=0;i<np;i++) while(v%P[i]==0){ v/=P[i]; e[i]++; } }
static long long valcap(const u8 *e){ long long x=1; for(int i=0;i<np;i++) for(int j=0;j<e[i];j++){ x*=P[i]; if(x>(long long)M) return (long long)M+1; } return x; }
static int kap_l(const u8 *a, const u8 *b){ u8 l[MAXP]; for(int i=0;i<np;i++) l[i]=a[i]>b[i]?a[i]:b[i]; long long L=valcap(l); return L>=M?1:(int)((M+L-1)/L); }
static int divides(const u8 *a, const u8 *b){ for(int i=0;i<np;i++) if(a[i]>b[i]) return 0; return 1; }
static int coprime(const u8 *a, const u8 *b){ for(int i=0;i<np;i++) if(a[i]&&b[i]) return 0; return 1; }
/* Processing order (Entry 288): any order is a choice of the strategy (note, "Order"). ORD 0: floor(M/d) ascending,
   larger d first; 1: floor(M/d) ascending, smaller d first; 4: ceil(M/d) ascending, smaller d first. */
static int ORD = 0;
static int keycmp(int a, int b){
    if(ORD==4){ int ka=(M+a-1)/a, kb=(M+b-1)/b; if(ka!=kb) return ka<kb?-1:1; return a<b?-1:(a>b); }
    int ca=M/a, cb=M/b; if(ca!=cb) return ca<cb?-1:1;
    if(ORD==1) return a<b?-1:(a>b);
    return a>b?-1:(a<b); }
static void sortpend(int *p, int k){ for(int i=1;i<k;i++){ int x=p[i], j=i-1; while(j>=0 && keycmp(p[j],x)>0){ p[j+1]=p[j]; j--; } p[j+1]=x; } }
static void sortplaced(St *s){ for(int i=1;i<s->n;i++){ u8 x[MAXP]; memcpy(x,s->D[i],MAXP); int j=i-1; while(j>=0 && memcmp(s->D[j],x,MAXP)>0){ memcpy(s->D[j+1],s->D[j],MAXP); j--; } memcpy(s->D[j+1],x,MAXP); } }
/* ---- memo ---- */
#define HBITS 25
typedef struct { u64 a, b; signed char v; } Ent;
static Ent *H;
static void hashst(const St *s, u64 *ha, u64 *hb){
    u64 a=1469598103934665603ULL, b=0x9E3779B97F4A7C15ULL;
    #define MIX(x) do{ a^=(u64)(x); a*=1099511628211ULL; b+=(u64)(x)+0x632BE59BD9B4E019ULL; b^=b>>29; b*=0xBF58476D1CE4E5B9ULL; }while(0)
    MIX(s->n); for(int i=0;i<s->n;i++) for(int j=0;j<np;j++) MIX(s->D[i][j]+1);
    MIX(1000+s->k); for(int i=0;i<s->k;i++) MIX(s->pend[i]); MIX(77777+s->used);
    *ha=a; *hb=b;
}
static int hget(u64 a, u64 b, int *v){ u64 i=a&((1ULL<<HBITS)-1); for(;;){ if(H[i].a==0&&H[i].b==0) return 0; if(H[i].a==a&&H[i].b==b){ *v=H[i].v; return 1; } i=(i+1)&((1ULL<<HBITS)-1); } }
static void hput(u64 a, u64 b, int v){ u64 i=a&((1ULL<<HBITS)-1); for(;;){ if((H[i].a==0&&H[i].b==0)||(H[i].a==a&&H[i].b==b)){ H[i].a=a; H[i].b=b; H[i].v=(signed char)v; return; } i=(i+1)&((1ULL<<HBITS)-1); } }
static u64 stk_a[4096], stk_b[4096]; static int nstk; static int capped;
static int isprimepiece(int v){ for(int i=0;i<np;i++) if(v==P[i]) return 1; return 0; }
/* regroup loose prime pieces into moduli <= M dividing no chosen point's modulus (strategy's choice) */
static int RULE = 2;   /* regrouping rule: 2 = a modulus may be formed if some multiple of it is surely not a point already
                          carrying it; 1 = only moduli dividing no point's modulus. Both are strategy choices; soundness
                          does not depend on them. */
static int okm(long long m, const St *s){ if(m>M) return 0; u8 e[MAXP]; vec(m,e); int c=0; for(int i=0;i<s->n;i++) if(divides(e,s->D[i])) c++;
    return RULE==2 ? (M/m > c) : (c==0); }
static int regroup(int *pc, int npc, const St *s, int *out){
    int band[MAXPD], nb=0, sm[MAXPD], ns=0, no=0;
    for(int i=0;i<npc;i++){ if(pc[i]>7) band[nb++]=pc[i]; else sm[ns++]=pc[i]; }
    /* descending */
    for(int i=0;i<nb;i++) for(int j=i+1;j<nb;j++) if(band[j]>band[i]){ int t=band[i]; band[i]=band[j]; band[j]=t; }
    for(int i=0;i<ns;i++) for(int j=i+1;j<ns;j++) if(sm[j]>sm[i]){ int t=sm[i]; sm[i]=sm[j]; sm[j]=t; }
    int usedb[MAXPD]={0}, useds[MAXPD]={0};
    for(int i=0;i<nb;i++){ if(usedb[i]) continue; usedb[i]=1; long long m=band[i];
        int done=0;
        for(int j=i+1;j<nb && !done;j++) if(!usedb[j] && band[j]==band[i] && okm(m*band[j],s)){ m*=band[j]; usedb[j]=1; done=1; }
        for(int j=i+1;j<nb && !done;j++) if(!usedb[j] && okm(m*band[j],s)){ m*=band[j]; usedb[j]=1; done=1; }
        for(int j=0;j<ns;j++) if(!useds[j] && okm(m*sm[j],s)){ m*=sm[j]; useds[j]=1; }
        out[no++]=(int)m; }
    for(int i=0;i<ns;i++){ if(useds[i]) continue; useds[i]=1; long long m=sm[i];
        for(int j=i+1;j<ns;j++) if(!useds[j] && okm(m*sm[j],s)){ m*=sm[j]; useds[j]=1; }
        out[no++]=(int)m; }
    return no;
}
static int val(St *s);
static int evalpend(const St *base, const int *pend, int k, int raw_extra_n, const int *extra, int doopts){
    /* builds the option(s) and returns the min value */
    St t=*base; int best=99;
    if(k+raw_extra_n>MAXPD) return 99;   /* referee 286-R fix C3: bound check before writing t.pend[] (pessimistic) */
    /* raw */
    t.k=0; for(int i=0;i<k;i++) t.pend[t.k++]=pend[i]; for(int i=0;i<raw_extra_n;i++) t.pend[t.k++]=extra[i];
    sortpend(t.pend,t.k); { int v=val(&t); if(v<best) best=v; }
    if(doopts && best>T){
        int loose[MAXPD], nl=0, rest[MAXPD], nr=0;
        for(int i=0;i<k;i++){ if(isprimepiece(pend[i])) loose[nl++]=pend[i]; else rest[nr++]=pend[i]; }
        for(int i=0;i<raw_extra_n;i++) loose[nl++]=extra[i];
        int out[MAXPD]; int no=regroup(loose,nl,base,out);
        St u=*base; u.k=0; for(int i=0;i<nr;i++) u.pend[u.k++]=rest[i]; for(int i=0;i<no;i++) u.pend[u.k++]=out[i];
        sortpend(u.pend,u.k);
        if(u.k!=t.k || memcmp(u.pend,t.pend,sizeof(int)*u.k)){ int v=val(&u); if(v<best) best=v; }
    }
    return best;
}
static int val0(St *s){
    if(s->used>T) return 99;
    if(s->k==0) return s->used;
    int d=s->pend[0]; u8 de[MAXP]; vec(d,de);
    int rest[MAXPD], nr=0; for(int i=1;i<s->k;i++) rest[nr++]=s->pend[i];
    int worst;
    { St t=*s; if(t.n>=MAXPL) return 99; memcpy(t.D[t.n],de,MAXP); t.n++; sortplaced(&t); t.k=0; for(int i=0;i<nr;i++) t.pend[t.k++]=rest[i]; t.used++; worst=val(&t); }
    if(worst>T) return 99;
    int cnt=M/d, tot=0;
    for(int i=0;i<s->n;i++){ if(i>0 && !memcmp(s->D[i],s->D[i-1],MAXP)) continue;
        int n=1; while(i+n<s->n && !memcmp(s->D[i+n],s->D[i],MAXP)) n++;
        int kk=kap_l(s->D[i],de); tot+= n<kk?n:kk; }
    if(tot<cnt) return worst;
    /* split pieces */
    int pp[MAXP*8], npp=0; for(int i=0;i<np;i++) for(int j=0;j<de[i];j++) pp[npp++]=P[i];
    int splitv = npp>1 ? evalpend(s,rest,nr,npp,pp,1) : 99;
    /* Entry 289 (named types): in case 2 the met points come from a set S of types with sum over S of
       min(n_D, kappa(lcm(D, d))) >= floor(M/d), and the strategy picks the best type in S. So the adversary's value is
       the largest t such that the types with opt >= t can supply floor(M/d) points. */
    int ov[MAXPL], oc[MAXPL], no=0;
    for(int i=0;i<s->n;i++){
        if(i>0 && !memcmp(s->D[i],s->D[i-1],MAXP)) continue;
        int n=1; while(i+n<s->n && !memcmp(s->D[i+n],s->D[i],MAXP)) n++;
        int kk=kap_l(s->D[i],de); int c = n<kk?n:kk;
        int opt;
        if(divides(de,s->D[i])) opt=splitv;
        else if(coprime(de,s->D[i])){
            St t=*s; for(int j=0;j<np;j++) t.D[i][j]+=de[j]; sortplaced(&t); t.k=0; for(int j=0;j<nr;j++) t.pend[t.k++]=rest[j];
            int v=val(&t); opt = v<splitv?v:splitv;
        } else {
            St t=*s; int g[MAXP*8], ng=0;
            for(int j=0;j<np;j++){ int mn=de[j]<t.D[i][j]?de[j]:t.D[i][j]; for(int r=0;r<mn;r++) g[ng++]=P[j]; if(de[j]>t.D[i][j]) t.D[i][j]=de[j]; }
            sortplaced(&t);
            int v=evalpend(&t,rest,nr,ng,g,1); opt = v<splitv?v:splitv;
        }
        ov[no]=opt>T?99:opt; oc[no]=c; no++;
    }
    /* largest t with sum of c over types with opt >= t at least cnt */
    for(int i=1;i<no;i++){ int x=ov[i], y=oc[i], j=i-1; while(j>=0 && ov[j]<x){ ov[j+1]=ov[j]; oc[j+1]=oc[j]; j--; } ov[j+1]=x; oc[j+1]=y; }
    { int acc=0, adv=0; for(int i=0;i<no;i++){ acc+=oc[i]; if(acc>=cnt){ adv=ov[i]; break; } }
      if(adv>worst) worst=adv; }
    return worst>T?99:worst;
}
static int val(St *s){
    u64 a,b; hashst(s,&a,&b); int v;
    if(hget(a,b,&v)) return v;
    for(int i=0;i<nstk;i++) if(stk_a[i]==a && stk_b[i]==b) return 99;   /* the strategy would loop: failure */
    if(++nstates>STATECAP){ capped=1; return 99; }
    if(nstk>=4096) return 99;
    stk_a[nstk]=a; stk_b[nstk]=b; nstk++;
    v=val0(s);
    nstk--;
    if(!capped) hput(a,b,v);
    return v;
}
/* referee 286-R fix C1: strict input. A line is "a1 .. an" or "L M a1 .. an": every token all digits, 2 <= a_i <= 10^6,
   pairwise distinct, n == NREQ (third argument, default 9; 0 = any n <= 40), and max = M when M is given. Anything else,
   including a line longer than the buffer, prints ERR, so a truncated or garbled line can never be certified. */
static int parse_line(char *line, long long *a, int nreq, char *why){
    char *tok[80]; int nt=0; char *sv=NULL;
    for(char *p=strtok_r(line," \t\r\n",&sv); p; p=strtok_r(NULL," \t\r\n",&sv)){ if(nt>=80){ strcpy(why,"too many tokens"); return -1; } tok[nt++]=p; }
    int i0=0; long long LM=-1;
    if(nt>0 && !strcmp(tok[0],"L")){ if(nt<2){ strcpy(why,"L without M"); return -1; }
        for(char *c=tok[1];*c;c++) if(*c<'0'||*c>'9'){ strcpy(why,"bad M"); return -1; }
        if(strlen(tok[1])>7){ strcpy(why,"bad M"); return -1; } LM=atoll(tok[1]); i0=2; }
    int n=0;
    for(int i=i0;i<nt;i++){ size_t L=strlen(tok[i]); if(L==0||L>7){ strcpy(why,"bad token"); return -1; }
        for(char *c=tok[i];*c;c++) if(*c<'0'||*c>'9'){ strcpy(why,"bad token"); return -1; }
        long long v=atoll(tok[i]); if(v<2||v>1000000){ strcpy(why,"value out of range"); return -1; }
        if(n>=40){ strcpy(why,"too many numbers"); return -1; } a[n++]=v; }
    if(n==0){ strcpy(why,"no numbers"); return -1; }
    if(nreq>0 && n!=nreq){ sprintf(why,"%d numbers, need %d",n,nreq); return -1; }
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) if(a[i]==a[j]){ strcpy(why,"repeated element"); return -1; }
    long long mx=0; for(int i=0;i<n;i++) if(a[i]>mx) mx=a[i];
    if(LM>=0 && LM!=mx){ strcpy(why,"max != M"); return -1; }
    return n;
}
int main(int argc, char **argv){
    T = argc>1 ? atoi(argv[1]) : 12; if(argc>2) STATECAP=atoll(argv[2]);
    int NREQ = argc>3 ? atoi(argv[3]) : 9;
    H = calloc(1ULL<<HBITS, sizeof(Ent)); if(!H){ fprintf(stderr,"no memory\n"); return 2; }
    char line[4096], cp[4096], why[64];
    while(fgets(line,sizeof line,stdin)){
        size_t ll=strlen(line);
        if(line[0]=='#'||line[0]=='\n') continue;
        if(ll==sizeof line-1 && line[ll-1]!='\n'){ printf("ERR line too long\n"); int c; while((c=getchar())!=EOF && c!='\n'); continue; }
        strcpy(cp,line); if(ll>0 && cp[ll-1]!='\n'){ cp[ll]='\n'; cp[ll+1]=0; }
        long long a[64]; int n=parse_line(line,a,NREQ,why);
        if(n<0){ printf("ERR malformed line (%s): %s", why, cp); continue; }
        M=0; for(int i=0;i<n;i++) if(a[i]>M) M=(int)a[i];
        /* primes of prod A */
        np=0; int bad=0;
        for(int i=0;i<n;i++){ long long v=a[i];
            for(long long q=2;q*q<=v;q++) while(v%q==0){ int j; for(j=0;j<np;j++) if(P[j]==q) break; if(j==np){ if(np>=MAXP){ bad=1; break; } P[np++]=(int)q; } v/=q; }
            if(bad) break;
            if(v>1){ int j; for(j=0;j<np;j++) if(P[j]==v) break; if(j==np){ if(np>=MAXP){ bad=1; break; } P[np++]=(int)v; } } }
        if(bad){ printf("ERR bad set (more than %d primes): %s", MAXP, cp); continue; }
        St s; memset(&s,0,sizeof s); s.k=n; for(int i=0;i<n;i++) s.pend[i]=(int)a[i]; sortpend(s.pend,s.k);
        int v=99, rule=0; long long st=0; int anycap=0;
        static const int ORDS[3]={0,1,4}; int ordu=0;
        for(int oi=0;oi<3 && v>T;oi++) for(int r=2;r>=1 && v>T;r--){ ORD=ORDS[oi]; RULE=r;
            memset(H,0,(1ULL<<HBITS)*sizeof(Ent)); nstates=0; capped=0; nstk=0;
            St s0=s; sortpend(s0.pend,s0.k); v=val(&s0); st+=nstates; anycap|=capped; rule=r; ordu=ORD; }
        printf("%s M=%d val=%d rule=%d ord=%d states=%lld%s set:", v<=T?"OK":"NO", M, v, rule, ordu, st, anycap?" CAPPED":"");
        for(int i=0;i<n;i++) printf(" %lld", a[i]);
        printf("\n"); fflush(stdout);
    }
    return 0;
}
