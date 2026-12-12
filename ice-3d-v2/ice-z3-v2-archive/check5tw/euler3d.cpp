// check5tw/euler3d.cpp -- direct count of Eulerian (3-in/3-out) orientations of
// the quotient graph Z^3 / <(a,0,0),(b,c,0),(0,0,N)>, written from the definition
// (2026-12-07).  Independent of tw.c and brute.c: sites are canonical coset
// representatives (x,y,z), 0<=x<a, 0<=y<c, 0<=z<N; each site s gets the three edges
// s ~ s+e1, s ~ s+e2, s ~ s+e3 (reduced mod the lattice), so the graph is 6-regular.
// Count: edge-by-edge frontier dynamic programming.  Vertices are processed in
// the order (y, z, x) (sweep along e2, i.e. across the twist, not along the
// transfer direction e3); when vertex v is processed every edge to an earlier
// vertex is oriented.  State = in-degree so far (0..3) of each "open" vertex
// (processed, with edges still unoriented), 2 bits per slot.  A vertex closes when
// its last edge is oriented and must then have in-degree exactly 3.
// Counts are unsigned __int128.  Usage: euler3d a b c N
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cstdint>
using namespace std;
typedef unsigned __int128 u128; typedef uint64_t u64;
static int A,B,C,NN;
static int canon(long x,long y,long z){
  long q = (y>=0)? y/C : -((-y+C-1)/C);   // floor(y/C)
  y -= q*C; x -= q*B; z = ((z%NN)+NN)%NN; x = ((x%A)+A)%A;
  return (int)(x + A*(y + C*z));
}
static void pr(u128 v){ char buf[64]; int i=63; buf[i]=0; if(!v){printf("0");return;} while(v){buf[--i]='0'+(int)(v%10); v/=10;} printf("%s",buf+i); }
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage: euler3d a b c N\n");return 1;}
  A=atoi(argv[1]);B=atoi(argv[2]);C=atoi(argv[3]);NN=atoi(argv[4]);
  int V=A*C*NN;
  vector<pair<int,int>> E;
  for(int z=0;z<NN;z++)for(int y=0;y<C;y++)for(int x=0;x<A;x++){
    int s=canon(x,y,z);
    E.push_back({s,canon(x+1,y,z)}); E.push_back({s,canon(x,y+1,z)}); E.push_back({s,canon(x,y,z+1)});
  }
  for(auto&e:E) if(e.first==e.second){fprintf(stderr,"loop edge, not supported\n");return 1;}
  // processing order: (y, z, x)
  vector<int> ord, pos(V);
  for(int y=0;y<C;y++)for(int z=0;z<NN;z++)for(int x=0;x<A;x++) ord.push_back(x+A*(y+C*z));
  for(int i=0;i<V;i++) pos[ord[i]]=i;
  // edges grouped by the later endpoint in the order
  vector<vector<int>> at(V);
  for(int i=0;i<(int)E.size();i++){ int u=E[i].first,v=E[i].second; at[max(pos[u],pos[v])].push_back(i); }
  vector<int> remain(V,6), slot(V,-1); vector<int> freeslots; for(int s=31;s>=0;s--) freeslots.push_back(s);
  vector<pair<u64,u128>> cur{{0,1}}, nxt; size_t peak=1; int maxopen=0, open=0;
  for(int t=0;t<V;t++){
    int v=ord[t];
    if(freeslots.empty()){fprintf(stderr,"too many open vertices\n");return 1;}
    slot[v]=freeslots.back(); freeslots.pop_back(); open++; maxopen=max(maxopen,open);
    for(int ei: at[t]){
      int u=E[ei].first, w=E[ei].second; int su=slot[u], sw=slot[w];
      remain[u]--; remain[w]--;
      bool cu = remain[u]==0, cw = remain[w]==0;
      nxt.clear();
      for(auto&st:cur){
        for(int o=0;o<2;o++){ // o=0: u->w (w gains), o=1: w->u (u gains)
          int du=((st.first>>(2*su))&3)+(o==1), dw=((st.first>>(2*sw))&3)+(o==0);
          if(du>3||dw>3) continue;
          if(du+remain[u]<3||dw+remain[w]<3) continue;
          if(cu&&du!=3) continue; if(cw&&dw!=3) continue;
          u64 k=st.first & ~(3ULL<<(2*su)) & ~(3ULL<<(2*sw));
          if(!cu) k|=(u64)du<<(2*su);
          if(!cw) k|=(u64)dw<<(2*sw);
          nxt.push_back({k,st.second});
        }
      }
      sort(nxt.begin(),nxt.end(),[](const pair<u64,u128>&x,const pair<u64,u128>&y){return x.first<y.first;});
      cur.clear();
      for(auto&p:nxt){ if(!cur.empty()&&cur.back().first==p.first) cur.back().second+=p.second; else cur.push_back(p); }
      peak=max(peak,cur.size());
      if(cu){ freeslots.push_back(su); slot[u]=-1; open--; }
      if(cw){ freeslots.push_back(sw); slot[w]=-1; open--; }
    }
  }
  u128 tot=0; for(auto&p:cur){ if(p.first!=0){fprintf(stderr,"nonempty final state\n");return 1;} tot+=p.second; }
  printf("Z(a=%d,b=%d,c=%d,N=%d) = ",A,B,C,NN); pr(tot); printf("   [V=%d E=%zu peak_states=%zu max_open=%d]\n",V,E.size(),peak,maxopen);
  return 0;
}
