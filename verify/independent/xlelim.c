// own GF(3) forward elimination, bit-sliced; reports total rank and number of pivots in quadratic columns
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef uint64_t u64;
int main(int argc,char**argv){
  int R=atoi(argv[2]),C=atoi(argv[3]),Q0=atoi(argv[4]);int W=(C+63)/64;
  FILE*f=fopen(argv[1],"rb");int8_t*buf=malloc(C);
  u64*P=calloc((size_t)R*W,8),*Mm=calloc((size_t)R*W,8);
  for(int r=0;r<R;r++){ if(fread(buf,1,C,f)!=(size_t)C){fprintf(stderr,"short\n");return 1;}
    for(int c=0;c<C;c++){int v=((buf[c]%3)+3)%3; if(v==1)P[(size_t)r*W+c/64]|=1ULL<<(c%64); if(v==2)Mm[(size_t)r*W+c/64]|=1ULL<<(c%64);} }
  fclose(f);
  int *done=calloc(R,sizeof(int)); int rank=0,qrank=0;
  int *order=malloc(R*sizeof(int)); for(int i=0;i<R;i++)order[i]=i;
  int rem=R; // rows order[0..rem-1] are not yet pivots
  double t0=omp_get_wtime();
  for(int c=0;c<C&&rem>0;c++){
    int w=c/64; u64 bit=1ULL<<(c%64); int pi=-1;
    for(int k=0;k<rem;k++){int r=order[k]; if((P[(size_t)r*W+w]|Mm[(size_t)r*W+w])&bit){pi=k;break;}}
    if(pi<0)continue;
    int pr=order[pi]; order[pi]=order[rem-1]; rem--;
    u64*pp=P+(size_t)pr*W,*pm=Mm+(size_t)pr*W;
    if(pm[w]&bit){for(int j=w;j<W;j++){u64 t=pp[j];pp[j]=pm[j];pm[j]=t;}} // normalize to +1
    rank++; if(c>=Q0)qrank++;
    #pragma omp parallel for schedule(dynamic,64)
    for(int k=0;k<rem;k++){int r=order[k]; u64*xp=P+(size_t)r*W,*xm=Mm+(size_t)r*W;
      int e= (xp[w]&bit)?1:((xm[w]&bit)?2:0); if(!e)continue;
      // x := x - e*pivot ; subtract pivot if e==1 (add negated), add pivot if e==2
      for(int j=w;j<W;j++){u64 yp,ym; if(e==1){yp=pm[j];ym=pp[j];}else{yp=pp[j];ym=pm[j];}
        u64 ap=xp[j],am=xm[j]; u64 az=~(ap|am), bz=~(yp|ym);
        xp[j]=(ap&bz)|(az&yp)|(am&ym); xm[j]=(am&bz)|(az&ym)|(ap&yp);}
      if((xp[w]|xm[w])&bit){fprintf(stderr,"elim error\n");exit(2);}
    }
    if(rank%4096==0)fprintf(stderr,"rank %d col %d t %.0f\n",rank,c,omp_get_wtime()-t0);
  }
  printf("%s rank %d quadratic %d time %.1f\n",argv[1],rank,qrank,omp_get_wtime()-t0);
  if(argc>5){FILE*o=fopen(argv[5],"w"); // pivot rows = rows not in order[0..rem-1]
    char*isrem=calloc(R,1); for(int k=0;k<rem;k++)isrem[order[k]]=1;
    for(int r=0;r<R;r++){ if(isrem[r])continue; int lead=-1;
      for(int c=0;c<C;c++){if((P[(size_t)r*W+c/64]|Mm[(size_t)r*W+c/64])>>(c%64)&1){lead=c;break;}}
      if(lead>=Q0){ for(int c=Q0;c<C;c++){int v=(P[(size_t)r*W+c/64]>>(c%64)&1)?1:((Mm[(size_t)r*W+c/64]>>(c%64)&1)?2:0); fputc('0'+v,o);} fputc(10,o);} }
    fclose(o);}
  return 0;}
