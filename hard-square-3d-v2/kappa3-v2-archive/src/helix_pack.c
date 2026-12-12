/* pack/unpack a helix vector: keep only entries of valid tuples (index order). usage: pack a B c in out [unpack] */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int main(int argc,char**argv){ int a=atoi(argv[1]),B=atoi(argv[2]),c=((atoi(argv[3])%a)+a)%a; int un=argc>6;
 unsigned m[64]; int np=0; for(unsigned x=0;x<(1u<<B);x++) if(!(x&(x>>1))) m[np++]=x;
 int64_t n=1; for(int i=0;i<a;i++) n*=np;
 FILE*fi=fopen(argv[4],"rb"),*fo=fopen(argv[5],"wb"); int64_t nv=0;
 for(int64_t j=0;j<n;j++){ int64_t r=j; unsigned mm[16]; for(int i=0;i<a;i++){mm[i]=m[r%np];r/=np;}
   int ok=1; for(int i=0;i<a;i++) if(((mm[i]>>(B-1))&1)&&(mm[(i+c)%a]&1)) ok=0;
   float v=0; if(!un){ if(fread(&v,4,1,fi)!=1) return 2; if(ok){fwrite(&v,4,1,fo);nv++;} }
   else { if(ok){ if(fread(&v,4,1,fi)!=1) return 2; nv++; } fwrite(&v,4,1,fo); } }
 fclose(fo); fprintf(stderr,"valid %lld\n",(long long)nv); return 0; }
