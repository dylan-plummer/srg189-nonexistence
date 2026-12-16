#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using U=uint64_t;
constexpr int n=28;
struct T{
 U p,m;
 T operator+(const T&b)const{
    U l=~(p|m),r=~(b.p|b.m);
    return {(l&b.p)|(r&p)|(m&b.m),(l&b.m)|(r&m)|(p&b.p)};
 }
 T operator-()const{return {m,p};}
 void put(int j,int x){
    if(x) (x==1?p:m)|=1UL<<(j&63);
 }
};
const int W=488;
struct alignas(64) Row{
 T a[W];
 void add(int start, Row&b,int c){
    if(c==1)for(int j=start;j<W;j++)a[j]=a[j]+b.a[j];
    if(c==2)for(int j=start;j<W;j++)a[j]=a[j]+-b.a[j];
 }
 int at(int i){
    T t=a[i/64];return (t.p>>(i&63)&1)+2*(t.m>>(i&63)&1);
 }
 void inv(){for(auto&x:a)x=-x;}
};
// Column order places the unreduced quartics first (permuted to limit fill
// imbalance), followed by 406 quadratics in lexicographic order.
int idx[n][n][n][n],pairid[n][n],C=0;
unsigned char S[n][n][n][n];

vector<int>order(30681);
void init(){
 iota(order.begin(),order.end(),0);
 shuffle(order.begin(),order.end(),mt19937(1));
 for(int i=0;i<n;i++)for(int j=i;j<n;j++){
    pairid[i][j]=pairid[j][i]=30681+C++;

 }
 for(int a=0;a<n;a++)for(int b=a;b<n;b++)for(int c=b;c<n;c++)for(int d=c;d<n;d++){
    array<int,4>x{a,b,c,d};int h;
    if(a==c||b==d)h=pairid[a][d];
    else {h=order[C++-406];}
    do{idx[x[0]][x[1]][x[2]][x[3]]=h;}while(next_permutation(x.begin(),x.end()));
 }
 assert(C==31087);
}
vector<Row*>M;

int co[32000];
void emit(){
 Row *u=new Row();M.push_back(u);
 for(int k=0;k<C;k++)u->a[k/64].put(k,(co[k]+3000)%3);
 fill_n(co,C,0);
}
void add(int x,int y,int i,int j,int s){
 for(int a=0;a<n;a++)for(int b=0;b<n;b++)
    co[idx[x][y][a][b]]+=s*S[i][j][a][b];
}
void build(){
 for(int i=0;i<n;i++)for(int j=i;j<n;j++){
    for(int h=0;h<n;h++)co[idx[i][j][h][h]]++;
    emit();
 }
 for(int i=0;i<n;i++)co[pairid[i][i]]++;
 emit();
 // B(q_i e_j - q_j e_i, q_k e_l - q_l e_k).
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
 for(int k=i;k<n;k++)for(int l=max(k+1,j);l<n;l++){
    add(i,k,j,l,1); add(j,k,i,l,-1);add(i,l,j,k,-1);add(j,l,i,k,1);emit();
 }
}
constexpr int K=4,G=8,sz=81;
Row tables[G][sz];
int encode[256];
vector<int> piv;
void elim(){
 const int R=M.size();
 int r=0,f=0;
 double start=omp_get_wtime();
 for(int a=0;a<16;a++)for(int b=0;b<16;b++)if(!(a&b)){
    int val=0;
    for(int i=3;i>=0;i--)val=val*3+((a>>i)&1)+2*((b>>i)&1);
    encode[a+16*b]=val;
 }
 while(f<C&&r<R){
    int h=f/64;
    int t=r,l=f;
    // Reduce each candidate on the current panel just once.
    int m=r;
    for(;l<C && t<r+K*G;l++){
       
       for(int i=t;i<R;i++){
          if(i>=m){
            for(int j=r;j<t;j++)M[i]->add(h,*M[j],3-M[i]->at(piv[j]));
            m++;
          }
          if(M[i]->at(l)){
             swap(M[t],M[i]);if(M[t]->at(l)==2)M[t]->inv();
             for(int j=r;j<m;j++)if(j!=t)M[j]->add(h,*M[t],3-M[j]->at(l));
             piv.push_back(l);t++;break;
          }
       }
    }
    // All visited rows have been reduced on the panel. For the rest,
    // add the negative pivot combinations by eight lookups of four trits.
    // A final incomplete panel needs only its pivot rows.
    if(m<R&&l<C){
     assert(t-r==K*G);
     for(int g=0;g<G;g++){
        int x=1;
        for(int i=0;i<K;i++,x*=3)for(int a=0;a<x;a++){
          auto &v=tables[g][a].a,&b=M[r+g*K+i]->a,&s=tables[g][a+x].a,&u=tables[g][a+2*x].a;
          for(int j=h;j<W;j++){s[j]=v[j]+-b[j];u[j]=v[j]+b[j];}
        }
     }
     #pragma omp parallel for schedule(static)
     for(int rr=m;rr<R;rr++){
        Row &e=*M[rr];Row *b[G];
        for(int g=0;g<G;g++){
          int k=r+g*K,o=piv[k];
          if(o%64<=60&&piv[k+3]==o+3){
             T z=e.a[o/64];int a=(z.p>>(o%64))&15,s=(z.m>>(o%64))&15;
             b[g]=&tables[g][encode[a+16*s]];
          }else b[g]=&tables[g][e.at(o)+3*e.at(piv[k+1])+9*e.at(piv[k+2])+27*e.at(piv[k+3])];
        }
        auto *out=e.a;
        #pragma omp simd
        for(int j=h;j<W;j++){
           T u=(b[0]->a[j]+b[1]->a[j])+(b[2]->a[j]+b[3]->a[j]);
           T v=(b[4]->a[j]+b[5]->a[j])+(b[6]->a[j]+b[7]->a[j]);
           out[j]=out[j]+(u+v);
        }
     }
    }
    f=l;r=t;
    if(r%8192==0)cerr<<r<<" "<<f<<" "<<omp_get_wtime()-start<<endl;
 }
 cerr<<"r "<<r<<" n "<<C<<" kernel "<<C-r<<" time "<<omp_get_wtime()-start<<endl;
}
int main(int argc,char**argv){
 init();
 ifstream in(argv[1],ios::binary);in.read((char*)S,sizeof S);assert(in);
 build();
 if(argc>2){assert(atoi(argv[2])>407&&atoi(argv[2])<=M.size());shuffle(M.begin()+407,M.end(),mt19937(42)); M.resize(atoi(argv[2]));}
 if(string(argv[1])=="s37" || string(argv[1])=="s38"){
 ifstream data(string(argv[1])+".p",ios::binary);
 for(int i=0;i<406;i++){
    unsigned char q[31087];data.read((char*)q,C);assert(data);
    for(int k=0;k<406;k++)co[30681+k]=q[k];
    for(int k=0;k<30681;k++)co[order[k]]=q[k+406];
    emit();swap(M.back(),M[i]);
 }
 }
 cerr<<"matrix "<<M.size()<<" by "<<C<<endl;
 elim();

 int ok=0;
 for(int i:piv)if(i>=30681)ok++;
 cout<<argv[1]<<" rank "<<piv.size()<<" quadratic "<<ok<<endl;
 ofstream out(string(argv[1])+".q");
 for(int i=0;i<piv.size();i++){
     auto v=M[i];int l=piv[i];assert(v->at(l)==1);
     if(l>=30681){
         for(int j=30681;j<C;j++)out<<v->at(j);
         out<<'\n';
     }
     for(int j=0;j<l/64;j++)assert(!(v->a[j].p|v->a[j].m));
     for(int j=l/64*64;j<l;j++)assert(!v->at(j));
 }
}
