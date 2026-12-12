/* Exact Collatz-Wielandt check of one popcount sector of the layer transfer
 * matrix T_{m,k} (Z^3 ice), WITHOUT the N(d) table.
 * Method: row transfer.  The layer is k rows (row j = sites s = i + m*j,
 * i = 0..m-1, bits m*j..m*j+m-1); each row is an m-cycle (axis-1 edges);
 * rows are joined by m column edges c_j (between row j and row j+1 mod k,
 * bit 1 = points +e2).  T(a,b) = sum_{c_0..c_{k-1}} prod_j Q(a_j,b_j;c_{j-1},c_j)
 * with Q = #row-cycle orientations giving row in-degree
 * h_i = 1 - a_i + b_i - cold_i + cnew_i.  The seam sigma = c_{k-1} is summed
 * outside; the state after row j lives on (a_{<=j}, b_{>j}, c_j), whose
 * popcount is p + pop(c_j) - pop(sigma) (flux conservation), so it is stored
 * in colex-ranked arrays.  All arithmetic exact (int128).
 * Usage: rowcw m k p vfile [scalebits]   (vfile: C(n,p) LE doubles, colex order)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <omp.h>
typedef __int128 i128;
static int64_t BIN[70][70];
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void pr128(i128 x,char*buf){char t[64];int l=0;if(x==0)t[l++]='0';while(x>0){t[l++]='0'+(int)(x%10);x/=10;}int p=0;while(l)buf[p++]=t[--l];buf[p]=0;}
static int64_t colex(uint64_t x){int64_t r=0;int t=0;for(int s=0;s<64;s++)if((x>>s)&1){r+=BIN[s][t+1];t++;}return r;}

int main(int argc,char**argv){
  int m=atoi(argv[1]),k=atoi(argv[2]),p=atoi(argv[3]);const char*vf=argv[4];
  int sb=argc>5?atoi(argv[5]):36; int n=m*k, M=1<<m;
  for(int a=0;a<70;a++){BIN[a][0]=1;for(int b=1;b<70;b++)BIN[a][b]=a?BIN[a-1][b-1]+BIN[a-1][b]:0;}
  double t0=now();
  int64_t SZ=BIN[n][p];
  /* read v */
  FILE*f=fopen(vf,"rb"); double*vd=malloc(SZ*sizeof(double));
  if(fread(vd,sizeof(double),SZ,f)!=(size_t)SZ){fprintf(stderr,"short read\n");return 1;}
  if(fgetc(f)!=EOF){fprintf(stderr,"file longer than C(n,p)\n");return 1;} fclose(f);
  double vmx=0; for(int64_t i=0;i<SZ;i++){if(!(vd[i]>0)){fprintf(stderr,"nonpositive v at %lld\n",(long long)i);return 1;} if(vd[i]>vmx)vmx=vd[i];}
  int64_t*vi=malloc(SZ*sizeof(int64_t));
  for(int64_t i=0;i<SZ;i++){double x=ceil(vd[i]/vmx*ldexp(1.0,sb)); vi[i]=x<1?1:(int64_t)x;}
  /* cycle table for one row, h in {0,1,2}^m base 3 */
  int P3[16];P3[0]=1;for(int i=1;i<16;i++)P3[i]=3*P3[i-1];
  int*cyc=calloc(P3[m],sizeof(int));
  for(int o=0;o<(1<<m);o++){int d[16]={0};for(int i=0;i<m;i++){if((o>>i)&1)d[(i+1)%m]++;else d[i]++;}int id=0;for(int i=0;i<m;i++)id+=d[i]*P3[i];cyc[id]++;}
  /* Q entries grouped by delta = pop(b)-pop(cold) */
  int ne[2*16+1]={0}; int (*E)[5]=malloc(sizeof(int[5])*M*M*M*M); int*gs[33];
  int tmpn=0; int (*tmp)[6]=malloc(sizeof(int[6])*M*M*M*M);
  for(int a=0;a<M;a++)for(int b=0;b<M;b++)for(int co=0;co<M;co++)for(int cn=0;cn<M;cn++){
    int id=0,ok=1; for(int i=0;i<m;i++){int h=1-((a>>i)&1)+((b>>i)&1)-((co>>i)&1)+((cn>>i)&1); if(h<0||h>2){ok=0;break;} id+=h*P3[i];}
    if(!ok||!cyc[id])continue; int dl=__builtin_popcount(b)-__builtin_popcount(co);
    tmp[tmpn][0]=a;tmp[tmpn][1]=b;tmp[tmpn][2]=co;tmp[tmpn][3]=cn;tmp[tmpn][4]=cyc[id];tmp[tmpn][5]=dl;tmpn++; ne[dl+m]++;}
  { int off=0; for(int d=0;d<=2*m;d++){gs[d]=(int*)(intptr_t)off; off+=ne[d];}
    int fill[33]={0}; for(int t=0;t<tmpn;t++){int d=tmp[t][5]+m; int pos=(int)(intptr_t)gs[d]+fill[d]++; for(int z=0;z<5;z++)E[pos][z]=tmp[t][z];} }
  int goff[34]; {int off=0;for(int d=0;d<=2*m;d++){goff[d]=off;off+=ne[d];}goff[2*m+1]=off;}
  fprintf(stderr,"nnz(Q)=%d\n",tmpn);
  /* state buffers */
  int64_t MX=BIN[n][n/2];
  i128 *bufA[16],*bufB[16]; for(int c=0;c<M;c++){bufA[c]=malloc(MX*sizeof(i128));bufB[c]=malloc(MX*sizeof(i128));}
  i128*tv=calloc(SZ,sizeof(i128));
  for(int sg=0;sg<M;sg++){
    double ts=now(); int ps=__builtin_popcount(sg);
    i128**old=bufA,**nw=bufB; int live[16]={0};
    /* initial: c_{-1}=sigma, state = v on b (class p) */
    for(int64_t i=0;i<SZ;i++)old[sg][i]=vi[i]; live[sg]=1;
    for(int j=0;j<k;j++){
      int lb=m*j, hb=n-m*j-m;
      int nlive[16]={0};
      for(int c=0;c<M;c++){int q=p+__builtin_popcount(c)-ps; if(q>=0&&q<=n){nlive[c]=1; memset(nw[c],0,BIN[n][q]*sizeof(i128));}}
      int64_t*rL=malloc(sizeof(int64_t)<<lb); for(int64_t L=0;L<(1LL<<lb);L++)rL[L]=colex(L);
      int64_t rR[16][70]; for(int r=0;r<M;r++)for(int c=0;c<=lb;c++){int64_t s=0;int t=0;for(int i=0;i<m;i++)if((r>>i)&1){s+=BIN[lb+i][c+t+1];t++;}rR[r][c]=s;}
      int W=lb+m+1; int64_t*rH=malloc(sizeof(int64_t)*W<<hb);
      for(int64_t H=0;H<(1LL<<hb);H++)for(int c=0;c<W;c++){int64_t s=0;int t=0;for(int i=0;i<hb;i++)if((H>>i)&1){s+=BIN[lb+m+i][c+t+1];t++;}rH[H*W+c]=s;}
      int64_t tot=1LL<<(lb+hb);
      #pragma omp parallel for schedule(dynamic,4096)
      for(int64_t t=0;t<tot;t++){
        int64_t L=t&((1LL<<lb)-1),H=t>>lb; int pl=__builtin_popcountll(L),u=pl+__builtin_popcountll(H);
        int d=p-ps-u; if(d< -m||d>m)continue; d+=m;
        int64_t base=rL[L]; const int64_t*rh=rH+H*W;
        for(int e=goff[d];e<goff[d+1];e++){
          int a=E[e][0],b=E[e][1],co=E[e][2],cn=E[e][3];
          if(!live[co]||!nlive[cn])continue;
          i128 x=old[co][base+rR[b][pl]+rh[pl+__builtin_popcount(b)]]; if(!x)continue;
          nw[cn][base+rR[a][pl]+rh[pl+__builtin_popcount(a)]]+=(i128)E[e][4]*x;
        }
      }
      free(rL);free(rH);
      i128**sw=old;old=nw;nw=sw; memcpy(live,nlive,sizeof live);
    }
    for(int64_t i=0;i<SZ;i++)tv[i]+=old[sg][i];
    fprintf(stderr,"sigma %2d done %.1fs\n",sg,now()-ts);
  }
  /* exact max/min ratio */
  int64_t im=0,in=0;
  for(int64_t i=1;i<SZ;i++){ if(tv[i]*vi[im]>tv[im]*vi[i])im=i; if(tv[i]*vi[in]<tv[in]*vi[i])in=i; }
  char a1[64],a2[64],b1[64],b2[64]; pr128(tv[im],a1);pr128(vi[im],a2);pr128(tv[in],b1);pr128(vi[in],b2);
  printf("m=%d k=%d p=%d size=%lld scalebits=%d CWupper %s/%s (=%.17g) CWlower %s/%s (=%.17g) time %.1fs\n",
    m,k,p,(long long)SZ,sb,a1,a2,(double)tv[im]/vi[im],b1,b2,(double)tv[in]/vi[in],now()-t0);
  return 0;
}
