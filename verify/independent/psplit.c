#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 28
int p,s,K,RQ; unsigned char (*Qp)[406],(*Qf)[406]; int mid[N][N];
int *cpre; // cpre[t][i][j] coefficient of x_i x_j in row t (i<=j<p)
int *clin; // clin[t][i][k] coefficient of x_i a_k  (i<p, k suffix index)
int *cs;   // cs[t][k]: coefficient of suffix var alone? (none: equations homogeneous quadratic; terms k*k excluded)
int x[N]; int *coef,*cst; long nodes=0,cand=0,pass=0; FILE*out;
static int md(int v){v%=3;return v<0?v+3:v;}
void leaf(){
  // system: for t<K: sum_k coef[t][k] a_k + cst[t] = 0
  static int A[500][N+1]; int rows=K;
  for(int t=0;t<K;t++){for(int k=0;k<s;k++)A[t][k]=md(coef[t*s+k]);A[t][s]=md(-cst[t]);}
  int piv[N],r=0;
  for(int c=0;c<s&&r<rows;c++){int h=-1;for(int t=r;t<rows;t++)if(A[t][c]){h=t;break;} if(h<0)continue;
    if(h!=r)for(int k=0;k<=s;k++){int tmp=A[h][k];A[h][k]=A[r][k];A[r][k]=tmp;}
    if(A[r][c]==2)for(int k=0;k<=s;k++)A[r][k]=md(2*A[r][k]);
    for(int t=0;t<rows;t++)if(t!=r&&A[t][c]){int f=A[t][c];for(int k=0;k<=s;k++)A[t][k]=md(A[t][k]-f*A[r][k]);}
    piv[r++]=c;}
  for(int t=r;t<rows;t++)if(A[t][s])return;
  int isp[N]={0};for(int t=0;t<r;t++)isp[piv[t]]=1;
  int fr[N],nf=0;for(int c=0;c<s;c++)if(!isp[c])fr[nf++]=c;
  long tot=1;for(int i=0;i<nf;i++)tot*=3;
  for(long z=0;z<tot;z++){int a[N];memcpy(a,x,sizeof(int)*p);long zz=z;int y[N];
    for(int i=0;i<nf;i++){y[fr[i]]=zz%3;zz/=3;}
    for(int t=r-1;t>=0;t--){int v=A[t][s];for(int i=0;i<nf;i++)v-=A[t][fr[i]]*y[fr[i]];y[piv[t]]=md(v);}
    for(int k=0;k<s;k++)a[p+k]=y[k];
    cand++; int nz=0;for(int i=0;i<N;i++)nz|=a[i]; if(!nz)continue;
    int ok=1;
    for(int t=0;t<RQ&&ok;t++){int v=0;for(int i=0;i<N;i++)if(a[i])for(int j=i;j<N;j++)if(a[j]&&Qf[t][mid[i][j]])v+=Qf[t][mid[i][j]]*a[i]*a[j]; if(v%3)ok=0;}
    if(ok){pass++;for(int i=0;i<N;i++)fputc('0'+a[i],out);fputc(10,out);}
  }
}
void dfs(int d){
  if(d==p){leaf();return;}
  for(int v=0;v<3;v++){
    x[d]=v;nodes++;
    if(v){ for(int t=0;t<K;t++){ int c=0; for(int i=0;i<d;i++)if(x[i])c+=cpre[(t*N+i)*N+d]*x[i]; c+=cpre[(t*N+d)*N+d]*v; cst[t]+=c*v;
                                    for(int k=0;k<s;k++)coef[t*s+k]+=clin[(t*N+d)*N+k]*v; } }
    dfs(d+1);
    if(v){ for(int t=0;t<K;t++){ int c=0; for(int i=0;i<d;i++)if(x[i])c+=cpre[(t*N+i)*N+d]*x[i]; c+=cpre[(t*N+d)*N+d]*v; cst[t]-=c*v;
                                    for(int k=0;k<s;k++)coef[t*s+k]-=clin[(t*N+d)*N+k]*v; } }
  }
  x[d]=0;
}
int main(int argc,char**argv){FILE*f=fopen(argv[1],"r");out=fopen(argv[2],"w");
  if(fscanf(f,"%d %d %d",&p,&K,&RQ)!=3)return 1; s=N-p;
  int k=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++){mid[i][j]=mid[j][i]=k++;}
  Qp=malloc(sizeof(*Qp)*K);Qf=malloc(sizeof(*Qf)*RQ);char buf[512];
  for(int t=0;t<K;t++){if(fscanf(f,"%s",buf)!=1)return 1;for(int c=0;c<406;c++)Qp[t][c]=buf[c]-'0';}
  for(int t=0;t<RQ;t++){if(fscanf(f,"%s",buf)!=1)return 1;for(int c=0;c<406;c++)Qf[t][c]=buf[c]-'0';}
  cpre=calloc((size_t)K*N*N,sizeof(int));clin=calloc((size_t)K*N*N,sizeof(int));coef=calloc((size_t)K*s,sizeof(int));cst=calloc(K,sizeof(int));
  for(int t=0;t<K;t++)for(int i=0;i<N;i++)for(int j=i;j<N;j++){int c=Qp[t][mid[i][j]];if(!c)continue;
     if(j<p) cpre[(t*N+i)*N+j]=c; else if(i<p) clin[(t*N+i)*N+(j-p)]=c; else {fprintf(stderr,"suffix-suffix term!\n");return 2;}}
  dfs(0); fclose(out);
  fprintf(stderr,"prefix nodes %ld candidates %ld pass_all_quadratics %ld\n",nodes,cand,pass);return 0;}
