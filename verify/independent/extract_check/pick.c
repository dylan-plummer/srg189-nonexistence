// keep catalogue records whose (seeded) hash of the line number falls below a threshold
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
int main(int c,char**v){double p=atof(v[1]);int r[33];uint64_t thr=(uint64_t)(p*4294967296.0);
 FILE*t=fopen(v[2],"w");
 while(fread(r,4,33,stdin)==33){uint32_t h=(uint32_t)((uint64_t)(uint32_t)r[0]*2654435761u+189u);h^=h>>15;h*=2246822519u;h^=h>>13;
  if(h<thr){fwrite(r,4,33,stdout);fprintf(t,"%d %d %d",r[0],r[1],r[32]);for(int i=0;i<30;i++)fprintf(t," %d",r[2+i]);fprintf(t,"\n");}}
 fclose(t);return 0;}
