// Exact integer evaluation of T w for integer w = round(v/max(v) * 2^SC), using unsigned __int128.
// Writes w (uint64) and Tw (lo,hi uint64 pairs). Same DP as layer.c (validated against explicit matrices).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128;
static int pairs[20][2], npairs=0;
int main(int argc,char**argv){
  int R=atoi(argv[1]),C=atoi(argv[2]),vper=atoi(argv[3]); const char*vin=argv[4]; int SC=atoi(argv[5]);
  int n=R*C; uint64_t N=1ULL<<n,S=1ULL<<(n+C+1);
  for(int nw=0;nw<8;nw++)for(int od=0;od<8;od++){int a=nw&1,fn=(nw>>1)&1,gn=(nw>>2)&1,b=od&1,fo=(od>>1)&1,go=(od>>2)&1; if(fo+go+a==fn+gn+b){pairs[npairs][0]=nw;pairs[npairs][1]=od;npairs++;}}
  double*v=malloc(8*N); FILE*F=fopen(vin,"rb"); if(fread(v,8,N,F)!=N) return 3; fclose(F);
  double mx=0; for(uint64_t a=0;a<N;a++) if(v[a]>mx) mx=v[a];
  uint64_t*w=malloc(8*N); for(uint64_t a=0;a<N;a++){ w[a]=(uint64_t)llround(ldexp(v[a]/mx,SC)); if(w[a]==0) w[a]=1; }
  u128*st=malloc(sizeof(u128)*S), *out=calloc(N,sizeof(u128));
  u128 LIM=((u128)1)<<124; int overflow=0;
  int nh0=vper?(1<<C):1;
  for(int h0=0;h0<nh0;h0++){
    #pragma omp parallel for
    for(uint64_t x=0;x<S;x++){ uint64_t sb=x&(N-1),f=(x>>n)&((1ULL<<C)-1),g=x>>(n+C); st[x]=(g==0&&(!vper||f==(uint64_t)h0))?w[sb]:0; }
    for(int j=0;j<R;j++){
      uint64_t G=1ULL<<(n+C);
      #pragma omp parallel for reduction(|:overflow)
      for(uint64_t x=0;x<G;x++){ u128 s=st[x]+st[x+G]; if(s>LIM) overflow=1; st[x]=s; st[x+G]=s; }
      for(int i=0;i<C;i++){
        int s=j*C+i; uint64_t m0=1ULL<<s,m1=1ULL<<(n+i),m2=1ULL<<(n+C);
        #pragma omp parallel for reduction(|:overflow)
        for(uint64_t y=0;y<(S>>3);y++){
          uint64_t x=y,lo;
          lo=x&(m0-1); x=((x>>s)<<(s+1))|lo; lo=x&(m1-1); x=((x>>(n+i))<<(n+i+1))|lo; lo=x&(m2-1); x=((x>>(n+C))<<(n+C+1))|lo;
          u128 o[8],q[8];
          for(int k=0;k<8;k++){ o[k]=st[x|((k&1)?m0:0)|((k&2)?m1:0)|((k&4)?m2:0)]; q[k]=0; }
          for(int p=0;p<npairs;p++) q[pairs[p][0]]+=o[pairs[p][1]];
          for(int k=0;k<8;k++){ if(q[k]>LIM) overflow=1; st[x|((k&1)?m0:0)|((k&2)?m1:0)|((k&4)?m2:0)]=q[k]; }
        }
      }
    }
    #pragma omp parallel for
    for(uint64_t a=0;a<N;a++){ u128 acc=0;
      if(vper){ uint64_t b=a|((uint64_t)h0<<n); acc=st[b]+st[b|(1ULL<<(n+C))]; }
      else for(uint64_t fg=0;fg<(1ULL<<(C+1));fg++) acc+=st[a|(fg<<n)];
      out[a]+=acc; }
  }
  fprintf(stderr,"overflow flag %d\n",overflow);
  char fn[256]; sprintf(fn,"%s.w",vin); F=fopen(fn,"wb"); fwrite(w,8,N,F); fclose(F);
  sprintf(fn,"%s.Tw",vin); F=fopen(fn,"wb"); for(uint64_t a=0;a<N;a++){ uint64_t lo=(uint64_t)out[a],hi=(uint64_t)(out[a]>>64); fwrite(&lo,8,1,F); fwrite(&hi,8,1,F);} fclose(F);
  return overflow;
}
