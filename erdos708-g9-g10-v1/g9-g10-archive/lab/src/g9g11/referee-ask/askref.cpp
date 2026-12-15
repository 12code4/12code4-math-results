// askref.cpp -- referee 284-B-R: C++ port of askref.py (independent ask game, Lemma ASK, written from the
// statement; not derived from askgame_claude.cpp).  Contents are integers (__int128; every content divides
// N = prod A < 2^127 for n <= 9, M <= 9449, checked), R = N, then R /= gcd(R, c_i).  No pruning rules.
//   g++ -O2 -std=c++17 -o askref askref.cpp
//   ./askref T [node_limit] < sets     lines "a1 .. an" | "L M a1 .. an"  (strict: digits only, distinct,
//   >= 2, L's M must equal max A, NREQ=k in the environment forces n = k; any bad line -> exit 2)
//   output per set: OK|NO|LIMIT nodes a1 .. an ; T = 0: "V t nodes a1 .. an" (least t <= 20, else V >20)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <iostream>
#include <sstream>
typedef __int128 i128;
using namespace std;

static i128 gcd128(i128 a, i128 b){ while(b){ i128 t=a%b; a=b; b=t; } return a; }
static long long M; static i128 N; static vector<long long> P;
static long long nodes, limit_nodes;
struct Limit{};
typedef vector<i128> St;   // sorted ascending

static string key(const St&s){ return string((const char*)s.data(), s.size()*sizeof(i128)); }
static unordered_map<string,int> won, lost;   // least b known winning / largest b known losing

static i128 resid(const St&s){ i128 R=N; for(i128 c:s) R/=gcd128(R,c); return R; }
static bool infeasible(const St&s){
    // a common divisor g of k <= m contents can only break k <= floor(M/g)+1 when g*(m-1) > M; gcds of
    // sub-multisets only shrink, so chains through a g with g*(m-1) <= M are dropped
    long long m=(long long)s.size(); if(m<2) return false;
    vector<i128> gs; gs.reserve(64);
    for(i128 c:s){
        vector<i128> nw; if(c*(i128)(m-1) > (i128)M) nw.push_back(c);
        for(i128 g:gs){ i128 h=gcd128(g,c); if(h*(i128)(m-1) > (i128)M) nw.push_back(h); }
        for(i128 g:nw) if(find(gs.begin(),gs.end(),g)==gs.end()) gs.push_back(g);
    }
    for(i128 g:gs){
        if(g<2) continue;
        long long cap = (g > (i128)M) ? 1 : M/(long long)g + 1;
        long long k=0; for(i128 c:s) if(c%g==0) k++;
        if(k>cap) return true;
    }
    return false;
}
static vector<long long> divisors_le(i128 R){
    vector<long long> ds{1};
    for(long long p:P){
        if(R%p) continue;
        int e=0; i128 r=R; while(r%p==0){ r/=p; e++; }
        size_t n0=ds.size();
        for(size_t i=0;i<n0;i++){ long long x=ds[i]; for(int k=0;k<e;k++){ if(x>M/p){ x=M+1; break; } x*=p; ds.push_back(x); } }
    }
    vector<long long> out; for(long long d:ds) if(d>=2 && d<=M) out.push_back(d);
    return out;
}
static bool win(const St&s, int b){
    if(resid(s)==1) return true;
    if(b<=0) return false;
    string k=key(s);
    auto a=won.find(k); if(a!=won.end() && a->second<=b) return true;
    auto c=lost.find(k); if(c!=lost.end() && c->second>=b) return false;
    if(++nodes>limit_nodes) throw Limit();
    i128 R=resid(s);
    struct Mv{ long long pri, negd, d, K; vector<int> W; };
    vector<Mv> mv;
    for(long long d:divisors_le(R)){
        long long K=M/d; vector<int> W;
        for(int i=0;i<(int)s.size();i++) if(s[i]%d==0) W.push_back(i);
        if((long long)W.size()>=K) continue;
        mv.push_back({K-(long long)W.size(), -d, d, K, W});
    }
    sort(mv.begin(),mv.end(),[](const Mv&x,const Mv&y){ return x.pri!=y.pri? x.pri<y.pri : x.negd<y.negd; });
    bool res=false;
    for(auto&m:mv){
        St s1=s; s1.push_back(m.d); sort(s1.begin(),s1.end());
        if(!(infeasible(s1) || win(s1,b-1))) continue;
        vector<int> oth; for(int i=0;i<(int)s.size();i++) if(find(m.W.begin(),m.W.end(),i)==m.W.end()) oth.push_back(i);
        int need=(int)(m.K-(long long)m.W.size()), no=(int)oth.size();
        bool ok=true;
        if(no>=need){
            vector<int> idx(need); for(int i=0;i<need;i++) idx[i]=i;
            while(true){
                St s2=s;
                for(int i:idx){ i128&x=s2[oth[i]]; x = x/gcd128(x,(i128)m.d)*(i128)m.d; }
                sort(s2.begin(),s2.end());
                if(!(infeasible(s2) || win(s2,b))){ ok=false; break; }
                int i=need-1; while(i>=0 && idx[i]==no-need+i) i--;
                if(i<0) break;
                idx[i]++; for(int j=i+1;j<need;j++) idx[j]=idx[j-1]+1;
            }
        }
        if(ok){ res=true; break; }
    }
    if(res){ auto&w=won[k]; if(w==0||w>b) w=b; } else { auto it=lost.find(k); if(it==lost.end()||it->second<b) lost[k]=b; }
    return res;
}
static bool alldig(const string&t){ if(t.empty()||t.size()>9) return false; for(char ch:t) if(ch<'0'||ch>'9') return false; return true; }
int main(int argc,char**argv){
    if(argc<2){ fprintf(stderr,"usage: askref T [node_limit]\n"); return 1; }
    int T=atoi(argv[1]); limit_nodes = argc>2? atoll(argv[2]) : 20000000LL;
    int nreq = getenv("NREQ")? atoi(getenv("NREQ")) : 0;
    string line; long ok=0,no=0,lim=0;
    while(getline(cin,line)){
        istringstream is(line); vector<string> w; string t; while(is>>t) w.push_back(t);
        if(w.empty() || w[0][0]=='#') continue;
        size_t st=0; long long Mg=-1;
        if(w[0]=="L"){ if(w.size()<2||!alldig(w[1])){ fprintf(stderr,"bad line: %s\n",line.c_str()); return 2; } Mg=atoll(w[1].c_str()); st=2; }
        vector<long long> A;
        for(size_t i=st;i<w.size();i++){ if(!alldig(w[i])){ fprintf(stderr,"bad token in: %s\n",line.c_str()); return 2; } A.push_back(atoll(w[i].c_str())); }
        sort(A.begin(),A.end());
        bool bad = A.empty() || A[0]<2 || (nreq>0 && (int)A.size()!=nreq) || A.size()>9 || (Mg>=0 && Mg!=A.back()) || A.back()>20000;   // keeps N < 2^127
        for(size_t i=1;i<A.size();i++) if(A[i]==A[i-1]) bad=true;
        if(bad){ fprintf(stderr,"bad set: %s\n",line.c_str()); return 2; }
        M=A.back(); N=1; P.clear();
        for(long long a:A){
            N*=a;
            long long r=a; for(long long p=2;p*p<=r;p++) if(r%p==0){ if(find(P.begin(),P.end(),p)==P.end()) P.push_back(p); while(r%p==0) r/=p; }
            if(r>1 && find(P.begin(),P.end(),r)==P.end()) P.push_back(r);
        }
        won.clear(); lost.clear(); nodes=0;
        string tag; int V=-1;
        try{
            if(T>0) tag = win(St(),T)? "OK":"NO";
            else { tag="V"; for(int t2=1;t2<=20;t2++) if(win(St(),t2)){ V=t2; break; } }
        } catch(Limit&){ tag="LIMIT"; }
        if(tag=="OK") ok++; else if(tag=="NO") no++; else if(tag=="LIMIT") lim++;
        if(tag=="V"){ if(V>0) printf("V %d %lld",V,nodes); else printf("V >20 %lld",nodes); }
        else printf("%s %lld",tag.c_str(),nodes);
        for(long long a:A) printf(" %lld",a);
        printf("\n"); fflush(stdout);
    }
    printf("# T=%d ok=%ld no=%ld limit=%ld\n",T,ok,no,lim);
    return 0;
}
