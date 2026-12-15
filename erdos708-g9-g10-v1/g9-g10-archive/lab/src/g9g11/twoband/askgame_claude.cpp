// askgame_claude.cpp -- "ask game" certificate for h(A, I) <= T on every window I of length M = max A.
// Claude, 2026-12-14 (parallel two-band session).  C++ port of askgame_claude.py (same rules, same move set;
// the two programs must give the same verdict whenever neither hits its node limit).
// Soundness: Lemma ASK, notes/two-band-askgame-claude-2026-12-14.md.  Own code; no third-party code.
//
//   g++ -O2 -std=c++17 -o askgame askgame_claude.cpp
//   ./askgame T [node_limit] < sets      lines: "a1 .. an" | "U a1 .. an" | "L M a1 .. an"
//   output per set: OK|NO|TIMEOUT nodes a1 .. an     (OK = certificate found: h <= T on every window)
//   with T = 0: prints the least T (<= 2n) for which the game wins:  V <T> nodes a1 .. an
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <sstream>
#include <iostream>
using namespace std;

static const int MAXP = 24;
struct Vec { uint8_t e[MAXP]; };
static int np; static long long P[MAXP]; static int E[MAXP];
static long long M;
static long long nodes, node_limit;
struct Timeout {};

static inline bool veq(const Vec&a, const Vec&b){ return memcmp(a.e,b.e,np)==0; }
static inline bool vless(const Vec&a, const Vec&b){ return memcmp(a.e,b.e,np)<0; }
static inline bool vdiv(const Vec&d, const Vec&c){ for(int i=0;i<np;i++) if(d.e[i]>c.e[i]) return false; return true; }
// value of a vector, capped at M+1
static inline long long val(const Vec&a){ long long v=1; for(int i=0;i<np;i++) for(int k=0;k<a.e[i];k++){ v*=P[i]; if(v>M) return M+1; } return v; }

struct Div { Vec v; long long d; long long K; };
static vector<Div> alldiv;     // all divisors d of N with 2 <= d <= M, sorted by d descending

static void gen_divs(int i, Vec cur, long long v){
    if(i==np){ if(v>1){ Div x; x.v=cur; x.d=v; x.K=M/v; alldiv.push_back(x);} return; }
    Vec c=cur; long long w=v;
    for(int k=0;k<=E[i];k++){ c.e[i]=(uint8_t)k; gen_divs(i+1,c,w); w*=P[i]; if(w>M) break; }
}

typedef vector<Vec> State;      // sorted
static string keyof(const State&s){ string k; k.resize(s.size()*np); for(size_t i=0;i<s.size();i++) memcpy(&k[i*np], s[i].e, np); return k; }
static unordered_map<string, pair<int,int>> memo;

static void residual(const State&s, Vec&R){
    for(int i=0;i<np;i++){ int t=0; for(auto&c:s) t+=c.e[i]; R.e[i]=(uint8_t)(t>=E[i]?0:E[i]-t); }
}
// any k points with common divisor g need k <= floor(M/g)+1
static bool feas_rec(const State&s, int start, const Vec&g, int cnt){
    long long gv=val(g);
    if(gv>M){ if(cnt>=2) return false; }
    else { long long cap=M/gv+1; if(cnt>cap) return false; if(cap>=(long long)s.size()) return true; }
    for(int k=start;k<(int)s.size();k++){
        Vec h; bool one=true; for(int i=0;i<np;i++){ h.e[i]=min(g.e[i],s[k].e[i]); if(h.e[i]) one=false; }
        if(one) continue;
        if(!feas_rec(s,k+1,h,cnt+1)) return false;
    }
    return true;
}
static bool feasible(const State&s){
    for(int i=0;i<(int)s.size();i++) if(!feas_rec(s,i+1,s[i],1)) return false;
    return true;
}

static bool win(const State&s, int b){
    Vec R; residual(s,R);
    bool done=true; for(int i=0;i<np;i++) if(R.e[i]) { done=false; break; }
    if(done) return true;
    if(b<=0) return false;
    string key=keyof(s);
    auto it=memo.find(key);
    int lo=0, hi=99;
    if(it!=memo.end()){ lo=it->second.first; hi=it->second.second; }
    if(b>=hi) return true;
    if(b<=lo) return false;
    if(++nodes>node_limit) throw Timeout();
    int m=(int)s.size();
    // moves: divisors of R (alldiv is sorted by d descending)
    // keep d maximal within its floor class; among guaranteed-new moves (K > m) keep the divisibility-maximal ones
    vector<int> cand; cand.reserve(64);
    for(int j=0;j<(int)alldiv.size();j++) if(vdiv(alldiv[j].v,R)) cand.push_back(j);
    vector<int> risky, safe;
    for(size_t a=0;a<cand.size();a++){
        const Div&x=alldiv[cand[a]];
        bool dom=false;
        for(size_t c=0;c<a && !dom;c++){ const Div&y=alldiv[cand[c]]; if(y.K==x.K && y.d>x.d && vdiv(x.v,y.v)) dom=true; }
        if(dom) continue;
        if(x.K>m) safe.push_back(cand[a]); else risky.push_back(cand[a]);
    }
    { vector<int> keep; for(int j:safe){ bool dom=false; for(int c:keep) if(vdiv(alldiv[j].v,alldiv[c].v)) { dom=true; break; } if(!dom) keep.push_back(j); } safe.swap(keep); }
    vector<int> order=risky; order.insert(order.end(), safe.begin(), safe.end());
    bool res=false;
    for(int j:order){
        const Div&x=alldiv[j];
        long long K=x.K;
        vector<int> others; int W=0;
        for(int i=0;i<m;i++){ if(vdiv(x.v,s[i])) W++; else others.push_back(i); }
        if(W>=K) continue;
        bool ok=true;
        if(m>=K){
            int need=(int)(K-W); int no=(int)others.size();
            vector<int> idx(need); for(int i=0;i<need;i++) idx[i]=i;
            vector<string> seen;
            while(true){
                State ns=s;
                for(int i=0;i<need;i++){ Vec&c=ns[others[idx[i]]]; for(int q=0;q<np;q++) c.e[q]=max(c.e[q],x.v.e[q]); }
                sort(ns.begin(),ns.end(),vless);
                string k2=keyof(ns);
                if(find(seen.begin(),seen.end(),k2)==seen.end()){
                    seen.push_back(k2);
                    if(feasible(ns) && !win(ns,b)){ ok=false; break; }
                }
                int i=need-1; while(i>=0 && idx[i]==no-need+i) i--;
                if(i<0) break;
                idx[i]++; for(int q=i+1;q<need;q++) idx[q]=idx[q-1]+1;
            }
        }
        if(!ok) continue;
        State ns=s; ns.push_back(x.v); sort(ns.begin(),ns.end(),vless);
        if(feasible(ns) && !win(ns,b-1)) continue;
        res=true; break;
    }
    auto &mm=memo[key];
    if(mm.second==0){ mm.first=0; mm.second=99; }
    if(res) mm.second=min(mm.second,b); else mm.first=max(mm.first,b);
    return res;
}

int main(int argc, char**argv){
    if(argc<2){ fprintf(stderr,"usage: %s T [node_limit] < sets\n",argv[0]); return 1; }
    int T=atoi(argv[1]); node_limit=argc>2?atoll(argv[2]):5000000LL;
    string line; long nok=0,nno=0,nto=0;
    while(getline(cin,line)){
        istringstream is(line); vector<string> w; string t; while(is>>t) w.push_back(t);
        if(w.empty()||w[0][0]=='#') continue;
        size_t st=0; if(w[0]=="L") st=2; else if(!isdigit((unsigned char)w[0][0])) st=1;
        vector<long long> A; for(size_t i=st;i<w.size();i++) A.push_back(atoll(w[i].c_str()));
        sort(A.begin(),A.end());
        for(size_t i=1;i<A.size();i++) if(A[i]==A[i-1]){ fprintf(stderr,"repeated element in: %s\n",line.c_str()); return 2; }
        if(A.empty()||A[0]<2){ fprintf(stderr,"bad set: %s\n",line.c_str()); return 2; }
        M=A.back(); np=0;
        for(long long a:A){ long long r=a; for(long long p=2;p*p<=r;p++) if(r%p==0){ int e=0; while(r%p==0){r/=p;e++;} int k; for(k=0;k<np;k++) if(P[k]==p) break; if(k==np){ if(np==MAXP){fprintf(stderr,"too many primes\n");return 2;} P[np]=p;E[np]=0;np++; } E[k]+=e; }
            if(r>1){ int k; for(k=0;k<np;k++) if(P[k]==r) break; if(k==np){ if(np==MAXP){fprintf(stderr,"too many primes\n");return 2;} P[np]=r;E[np]=0;np++; } E[k]+=1; } }
        for(int k=0;k<np;k++) if(E[k]>250){ fprintf(stderr,"exponent too large\n"); return 2; }
        alldiv.clear(); Vec z; memset(z.e,0,sizeof z.e); gen_divs(0,z,1);
        sort(alldiv.begin(),alldiv.end(),[](const Div&a,const Div&b){ return a.d>b.d; });
        memo.clear(); nodes=0;
        const char*tag; int V=-1;
        try{
            if(T>0){ State s; tag=win(s,T)?"OK":"NO"; }
            else { tag="V"; for(int t2=1;t2<=2*(int)A.size();t2++){ State s; if(win(s,t2)){ V=t2; break; } } }
        } catch(Timeout&){ tag="TIMEOUT"; }
        if(!strcmp(tag,"OK")) nok++; else if(!strcmp(tag,"NO")) nno++; else if(!strcmp(tag,"TIMEOUT")) nto++;
        if(!strcmp(tag,"V")) printf("V %d %lld",V,nodes); else printf("%s %lld",tag,nodes);
        for(long long a:A) printf(" %lld",a); printf("\n"); fflush(stdout);
    }
    printf("# T=%d ok=%ld no=%ld timeout=%ld\n",T,nok,nno,nto);
    return 0;
}
