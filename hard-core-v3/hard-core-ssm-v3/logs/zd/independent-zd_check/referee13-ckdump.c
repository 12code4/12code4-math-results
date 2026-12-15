#include "../zdcommon.h"
int main(int argc,char**argv){ D=atoi(argv[1]); if(parse_ranks(argv[2]))return 1; build_ck();
 int UN=2*D-1;
 for(int c=0;c<3;c++)for(int r=1;r<=D;r++)for(int x=0;x<2*D;x++)for(int y=0;y<2*D;y++)for(int rel=0;rel<2;rel++){
  int ok=1; if(x!=UN&&x>2*r-2)ok=0; if(y!=UN&&y>2*r-2)ok=0; if(rel&&!(x==UN&&y==UN))ok=0; if(c==0&&r!=1)ok=0; if(c==1&&r<2)ok=0;
  if(x==y && !(x==UN)) ok=0;
  if(ok) printf("%d %d %d %d %d %d\n",c,r,x,y,rel,CK[c][r][x][y][rel]);}
}
