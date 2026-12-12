/* Independent brute-force count of "free walks" (SAWs with the L<R<S kill rule).
   Written from the specification only.  Usage: brute NMAX */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define G 64
#define OFF 32
static const int DX[4]={1,0,-1,0}, DY[4]={0,1,0,-1};  /* E N W S (ccw order) */
static int idx[G][G];          /* -1 if unvisited, else index on walk */
static int px[64], py[64], dir[64]; /* dir[i] = direction v_{i-1}->v_i, i>=1 */
static long long cnt[64];
static int NMAX;
/* rank of turn from 'in' to 'out': L=0, R=1, S=2 ; back = -1 */
static int rk(int in,int out){int d=(out-in)&3; return d==0?2:d==1?0:d==3?1:-1;}
static int killed(int j){ /* new vertex v_j already placed in px/py/dir */
  int x=px[j], y=py[j];
  for(int a=0;a<4;a++){
    int i=idx[x+DX[a]][y+DY[a]];
    if(i<1 || i>j-2) continue;
    int in=dir[i], out=dir[i+1];
    int toj=(a+2)&3;  /* direction v_i -> v_j */
    int r1=rk(in,out), r2=rk(in,toj);
    if(r1<0||r2<0){fprintf(stderr,"bug\n");exit(1);}
    if(r1<r2) return 1;
  }
  return 0;
}
static void rec(int n){
  cnt[n]++;
  if(n==NMAX) return;
  for(int a=0;a<4;a++){
    int x=px[n]+DX[a], y=py[n]+DY[a];
    if(idx[x][y]>=0) continue;
    px[n+1]=x; py[n+1]=y; dir[n+1]=a; idx[x][y]=n+1;
    if(!killed(n+1)) rec(n+1);
    idx[x][y]=-1;
  }
}
int main(int argc,char**argv){
  NMAX=argc>1?atoi(argv[1]):16;
  memset(idx,-1,sizeof idx);
  px[0]=py[0]=OFF; idx[OFF][OFF]=0;
  rec(0);
  for(int n=0;n<=NMAX;n++) printf("%lld%c",cnt[n],n==NMAX?'\n':' ');
  return 0;
}
