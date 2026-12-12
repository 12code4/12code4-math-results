// fcheck.cpp -- independent re-implementation of the window-free, A-free Hall certificate
// (Lemmas dc1-dc3 and Proposition dR of part2.tex, Section "The finite certificate"), written by the
// second checker of the n^2/2 bridge run from the paper's statement only (the lead's cert*.c not read).
// stdin: lines "n M mask"; stdout: one line per cell.  All certificate arithmetic is exact (int64);
// doubles are used only to PROPOSE (theta, eta); every pass is decided by an exact integer min cut.
// mask bits: 1 V=empty; 2 V={v}, v^2>M; 4 V={v}, v^2<=M; 8 V={v,w}, v|w; 16 antichain pair; 32 |V|>=3.
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
static int n; static ll M;
static vector<int> sv;            // occurring small values, increasing
static vector<int> sidx;          // value -> index or -1
static vector<int> n1, selfp, cntx; static vector<vector<int>> adj;
static vector<ll> Ssuf;           // Ssuf[c] = # two-piece elements with smaller piece >= sv[c]
static vector<int> bv; static vector<ll> bmu;   // big values and their element counts
static vector<vector<int>> CL, CB, OB; static vector<int> fl, flb;
static vector<vector<int>> mult;  // mult[c] = indices of occurring small multiples of sv[c] (incl. itself)
// V state
static vector<int> cnt; static ll Tv, E2v, Pv; static int Vsize;
static ll stS, stC, stX, stLeaf, stNode, stFlow, stQuick;
static ll cdiv(ll a, ll b){ return (a + b - 1) / b; }
static void addVal(int u){ int a=0; for(int y: adj[u]) if(cnt[y]>0) a++; E2v += a + selfp[u]; Tv += n1[u]-a; Pv += cntx[u]; Vsize++; }
static void remVal(int u){ int a=0; for(int y: adj[u]) if(cnt[y]>0) a++; E2v -= a + selfp[u]; Tv -= n1[u]-a; Pv -= cntx[u]; Vsize--; }
static void incVal(int u){ if(cnt[u]++==0) addVal(u); }
static void decVal(int u){ if(--cnt[u]==0) remVal(u); }

// ---- exact min cut (Dinic on a dense matrix) ----
static int NN; static vector<vector<ll>> cap; static vector<int> lvl, itp;
static bool bfs(int s,int t){ fill(lvl.begin(),lvl.begin()+NN,-1); lvl[s]=0; deque<int> q{ s };
  while(!q.empty()){ int u=q.front(); q.pop_front(); for(int v=0;v<NN;v++) if(cap[u][v]>0&&lvl[v]<0){ lvl[v]=lvl[u]+1; q.push_back(v);} }
  return lvl[t]>=0; }
static ll dfsf(int u,int t,ll f){ if(u==t) return f; for(int &v=itp[u]; v<NN; v++) if(cap[u][v]>0&&lvl[v]==lvl[u]+1){ ll d=dfsf(v,t,min(f,cap[u][v])); if(d>0){ cap[u][v]-=d; cap[v][u]+=d; return d; } } return 0; }

static const ll Q = 256;   // theta = p/Q, eta = q/Q
struct Plane { double A,B,C; };
// test (C) of Proposition dR for the antichain W (indices), lower bound UW, and current V state.
static bool testC(const vector<int>& W, ll UW){
  ll E2p = min<ll>(n, E2v); ll need = n + E2p - UW; if(need<=0) return true;
  int B = bv.size(); vector<int> P; vector<ll> l; ll Mdead=0;
  for(int i=0;i<B;i++){ ll li = flb[i]; for(int w: W) li -= CB[w][i]; if(li>=1){ P.push_back(i); l.push_back(li);} else Mdead += bmu[i]; }
  if(UW < Tv + E2p + Mdead) return false;      // plane of R'=empty is negative on the whole box
  int m = P.size(); ll O=0; vector<ll> Oi(m,0);
  for(int a=0;a<m;a++) for(int b=0;b<m;b++) if(a!=b){ Oi[a]+=OB[P[a]][P[b]]; }
  for(int a=0;a<m;a++) O+=Oi[a];
  // X* = least X>=1 with X^2 >= need*(X+O)
  ll X = (ll)((need + sqrt((double)need*need + 4.0*need*O))/2.0); if(X<1) X=1;
  while(X>1 && (X-1)*(X-1) >= need*((X-1)+O)) X--; while(X*X < need*(X+O)) X++;
  NN = m+2; int s=m, t=m+1;
  if((int)cap.size()<NN){ cap.assign(NN, vector<ll>(NN)); lvl.assign(NN,0); itp.assign(NN,0);} 
  vector<Plane> pl; const double H = 16.0; ll p=Q, q=0; set<pair<ll,ll>> seen;
  for(int it=0; it<40; it++){
    if(!seen.insert({p,q}).second) return false;
    ll base=0;
    { // shortcut: max flow >= 0, so base alone is an exact lower bound of twice the scaled minimum
      ll b0=0; for(int a=0;a<m;a++){ ll c=2*((Q+q)*l[a]-p*bmu[P[a]])-Q*Oi[a]; if(c<0) b0+=c; }
      if(b0 + 2*Q*(UW-n-E2p) + 2*p*(n-Tv-Mdead) - 2*q*(X-1) >= 0){ stQuick++; return true; } }
    for(int a=0;a<NN;a++) fill(cap[a].begin(), cap[a].begin()+NN, 0);
    for(int a=0;a<m;a++){ ll ai=(Q+q)*l[a]-p*bmu[P[a]]; ll c=2*ai-Q*Oi[a]; if(c<0){ cap[s][a]=-c; base+=c;} else cap[a][t]=c;
      for(int b=0;b<m;b++) if(a!=b) cap[a][b]=Q*OB[P[a]][P[b]]; }
    ll flow=0; stFlow++;
    while(bfs(s,t)){ fill(itp.begin(),itp.begin()+NN,0); ll f; while((f=dfsf(s,t,LLONG_MAX))>0) flow+=f; }
    ll F2 = base+flow + 2*Q*(UW-n-E2p) + 2*p*(n-Tv-Mdead) - 2*q*(X-1);
    if(F2>=0) return true;
    // minimiser R' = source side
    bfs(s,t); ll sl=0, smu=0, pr=0; vector<int> R; for(int a=0;a<m;a++) if(lvl[a]>=0) R.push_back(a);
    for(int a: R){ sl+=l[a]; smu+=bmu[P[a]]; } for(size_t x=0;x<R.size();x++) for(size_t y=x+1;y<R.size();y++) pr+=OB[P[R[x]]][P[R[y]]];
    pl.push_back({ double(sl-pr+UW-n-E2p), double(sl-(X-1)), double(n-Tv-Mdead-smu) });
    // maximise min_k (A + B*eta + C*theta) over theta in [0,1], eta in [0,H]: vertex enumeration
    int K=pl.size(); double best=-1e300, bt=1, be=0;
    auto ev=[&](double th,double e){ if(th<-1e-12||th>1+1e-12||e<-1e-12||e>H+1e-12) return; double z=1e300; for(auto&g: pl) z=min(z,g.A+g.B*e+g.C*th); if(z>best){best=z;bt=th;be=e;} };
    ev(0,0);ev(1,0);ev(0,H);ev(1,H);
    for(int i=0;i<K;i++) for(int j=i+1;j<K;j++){
      double dA=pl[i].A-pl[j].A, dB=pl[i].B-pl[j].B, dC=pl[i].C-pl[j].C;
      if(fabs(dB)>1e-12){ ev(0,-dA/dB); ev(1,-(dA+dC)/dB); }
      if(fabs(dC)>1e-12){ ev(-dA/dC,0); ev(-(dA+dB*H)/dC,H); }
      for(int k=j+1;k<K;k++){ double eA=pl[i].A-pl[k].A, eB=pl[i].B-pl[k].B, eC=pl[i].C-pl[k].C; double det=dB*eC-dC*eB; if(fabs(det)>1e-12){ double e=(-dA*eC+dC*eA)/det, th=(-dB*eA+dA*eB)/det; ev(th,e);} }
    }
    if(best < -1e-9) return false;
    p = llround(bt*Q); q = llround(be*Q); if(p<0)p=0; if(p>Q)p=Q; if(q<0)q=0;
    if(seen.count({p,q})){ // try grid neighbours of the LP point
      bool found=false; for(ll dp=-1;dp<=1&&!found;dp++) for(ll dq=-1;dq<=1&&!found;dq++){ ll p2=p+dp,q2=q+dq; if(p2<0||p2>Q||q2<0) continue; if(!seen.count({p2,q2})){p=p2;q=q2;found=true;} }
      if(!found) return false; }
  }
  return false;
}
static void testNode(const vector<int>& W, ll UW){
  if(UW >= n + min<ll>(n,E2v)) { stS++; return; }
  if(testC(W,UW)) stC++; else stX++;
}
static vector<vector<int>> rem; static vector<int> Wst;
static void dfs(int depth, ll LB){
  stNode++;
  if(depth>=1 && Vsize>=3) testNode(Wst, LB);
  int ns=sv.size(); int last = depth? Wst.back() : -1;
  if(depth>=(int)rem.size()){ fprintf(stderr,"depth\n"); exit(2); }
  vector<int>& r=rem[depth];
  if(depth==0) for(int c=0;c<ns;c++) r[c]=fl[c]; else { const vector<int>& pr=rem[depth-1]; const vector<int>& cl=CL[last]; for(int c=last+1;c<ns;c++) r[c]=pr[c]-cl[c]; }
  for(int c=last+1;c<ns;c++){
    if(cnt[c]>0) continue;
    ll g = r[c]>0? r[c]:0;
    if(LB+g >= n + min<ll>(n, Pv + Ssuf[c])) { stLeaf++; continue; }
    for(int u: mult[c]) incVal(u);
    Wst.push_back(c); dfs(depth+1, LB+g); Wst.pop_back();
    for(int k=(int)mult[c].size()-1;k>=0;k--) decVal(mult[c][k]);
  }
}
int main(){
  int mask; 
  while(scanf("%d %lld %d",&n,&M,&mask)==3){
    clock_t t0=clock();
    vector<int> spf(M+1); for(ll i=0;i<=M;i++) spf[i]=i;
    for(ll i=2;i*i<=M;i++) if(spf[i]==i) for(ll j=i*i;j<=M;j+=i) if(spf[j]==j) spf[j]=i;
    map<int,ll> big; vector<int> one; vector<pair<int,int>> two; ll gplus=0;
    for(ll d=M/(2*n-1)+1; d<=M; d++){
      vector<int> fs; ll x=d; while(x>1){ fs.push_back(spf[x]); x/=spf[x]; }
      if(fs.size()<3) continue; int pmax=fs.back(); if(pmax>2*n-2) continue;
      if(M/(d/pmax) > 2*n-2) continue;
      gplus++;
      vector<ll> divs{1}; for(int pp: fs){ size_t z=divs.size(); for(size_t i=0;i<z;i++) divs.push_back(divs[i]*pp); }
      ll beta=d; for(ll e: divs) if(2*n*e>M && e<beta) beta=e;
      ll c=d/beta;
      if(beta>=2*n){ if(2*n*c>M){ fprintf(stderr,"big with two pieces\n"); return 2;} big[beta]++; }
      else if(2*n*c>M){ if(c>=2*n){fprintf(stderr,"c>=2n\n"); return 2;} two.push_back({(int)beta,(int)c}); }
      else one.push_back(beta);
    }
    set<int> svs(one.begin(),one.end()); for(auto&e: two){ svs.insert(e.first); svs.insert(e.second);} 
    sv.assign(svs.begin(),svs.end()); int ns=sv.size(); sidx.assign(2*n+1,-1); for(int i=0;i<ns;i++) sidx[sv[i]]=i;
    n1.assign(ns,0); selfp.assign(ns,0); cntx.assign(ns,0); adj.assign(ns,{}); cnt.assign(ns,0);
    for(int b: one) n1[sidx[b]]++;
    for(auto&e: two){ int x=sidx[e.first], y=sidx[e.second]; if(e.first>e.second){fprintf(stderr,"order\n");return 2;} cntx[x]++; if(x==y){ n1[x]++; selfp[x]++; } else { n1[x]++; n1[y]++; adj[x].push_back(y); adj[y].push_back(x);} }
    Ssuf.assign(ns+1,0); for(int c=ns-1;c>=0;c--) Ssuf[c]=Ssuf[c+1]+cntx[c];
    bv.clear(); bmu.clear(); for(auto&kv: big){ bv.push_back(kv.first); bmu.push_back(kv.second);} int B=bv.size();
    fl.assign(ns,0); for(int i=0;i<ns;i++) fl[i]=M/sv[i]; flb.assign(B,0); for(int i=0;i<B;i++) flb[i]=M/bv[i];
    auto clcm=[&](ll a,ll b){ ll g=__gcd(a,b); return (int)cdiv(M*g, a*b); };   // ceil(M/lcm(a,b)); M*g < 2^63
    CL.assign(ns, vector<int>(ns)); for(int i=0;i<ns;i++) for(int j=0;j<ns;j++) CL[i][j]=clcm(sv[i],sv[j]);
    CB.assign(ns, vector<int>(B)); for(int i=0;i<ns;i++) for(int j=0;j<B;j++) CB[i][j]=clcm(sv[i],bv[j]);
    OB.assign(B, vector<int>(B)); for(int i=0;i<B;i++) for(int j=0;j<B;j++) OB[i][j]=clcm(bv[i],bv[j]);
    mult.assign(ns,{}); for(int c=0;c<ns;c++) for(int u=sv[c]; u<2*n; u+=sv[c]) if(sidx[u]>=0) mult[c].push_back(sidx[u]);
    rem.assign(64, vector<int>(ns)); Tv=E2v=Pv=0; Vsize=0; stS=stC=stX=stLeaf=stNode=stFlow=stQuick=0; cap.clear();
    vector<int> W;
    if(mask&1){ W.clear(); testNode(W,0); }
    if(mask&(2|4)) for(int c=0;c<ns;c++){ bool sq=(ll)sv[c]*sv[c]>M; if(!((sq&&(mask&2))||(!sq&&(mask&4)))) continue; incVal(c); W.assign(1,c); testNode(W,fl[c]); decVal(c); }
    if(mask&8) for(int c=0;c<ns;c++) for(int u: mult[c]) if(u!=c){ incVal(c); incVal(u); W.assign(1,c); testNode(W,fl[c]); decVal(u); decVal(c); }
    if(mask&16) for(int c=0;c<ns;c++) for(int u=c+1;u<ns;u++) if(sv[u]%sv[c]!=0){ incVal(c); incVal(u); W={c,u}; testNode(W, fl[c]+max(0,fl[u]-CL[c][u])); decVal(u); decVal(c); }
    if(mask&32){ Wst.clear(); dfs(0,0); }
    if(Vsize!=0||Tv!=0||E2v!=0){ fprintf(stderr,"state leak\n"); return 2; }
    printf("%d %lld %d %s S=%lld C=%lld X=%lld leaves=%lld nodes=%lld flows=%lld quick=%lld G=%lld ns=%d B=%d t=%.2f\n", n,M,mask, stX==0?"PASS":"FAIL", stS,stC,stX,stLeaf,stNode,stFlow,stQuick,gplus,ns,B, double(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);
  }
  return 0;
}
