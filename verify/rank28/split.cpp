#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using U=unsigned;
int pow3[18];
struct T{
 U p=0,m=0;
 void put(int j,int x){
    if(x)(x==1?p:m)|=1u<<j;
 }
 int at(int i) const {return (p>>i&1)+2*(m>>i&1);}
 T operator+(T b)const{
    U l=~(p|m),r=~(b.p|b.m);
    return {(l&b.p)|(r&p)|(m&b.m),(l&b.m)|(r&m)|(p&b.p)};
 }
 T operator-()const{return {m,p};}
 int dot(T b)const{
    int h=__builtin_popcount((p&b.p)|(m&b.m))-__builtin_popcount((m&b.p)|(p&b.m));
    return (h+30)%3;
 }
};
T dotrows[3360],coeff[820][28];
int n,r,s;
vector<T>pre[2];
long long candidates=0,sizes=0,sols=0;
void check(T x){
    #pragma omp atomic
    candidates++;
    if(!(x.p|x.m))return;
    for(int j=r;j<r+s;j++){
       T a;
       for(U z=x.p;z;z&=z-1)a=a+coeff[j][__builtin_ctz(z)];
       for(U z=x.m;z;z&=z-1)a=a+-coeff[j][__builtin_ctz(z)];
       if(a.dot(x))return;
    }
    #pragma omp atomic
    sols++;
    int c=0;
    for(auto w:dotrows)c+=!x.dot(w);
    if(c==1092){
        #pragma omp atomic
        sizes++;
        #pragma omp critical
        {cout<<"test ";for(int j=0;j<28;j++)cout<<x.at(j);cout<<"\n";}
    }
}
struct Search{
 T e[28];
 void list(T x,int k){
    if(k<n){check(x);return;}
    if(e[k].p){
        T y=x;
        y.put(k,(6-e[k].at(28)-e[k].dot(x))%3);
        list(y,k-1);
    }else{
        for(int i=0;i<=2;i++){T y=x;y.put(k,i);list(y,k-1);}
    }
 }
 void go(int code){
    T u;
    for(int a=code,j=0;a;a/=3,j++)u.put(j,a%3);
    if(code && u.at(__builtin_ctz(u.p|u.m))==2)return;
    int z=pow3[n/2];
    auto p=&pre[0][(code%z)*r],q=&pre[1][(code/z)*r];
    for(int j=0;j<r;j++){
       T a=p[j]+q[j];
       int f=a.dot(u);
       a.p>>=n;a.p<<=n;a.m>>=n;a.m<<=n;
       a.put(28,f);
       while(a.p|a.m){
          int k=__builtin_ctz(a.p|a.m);
          if(k==28)return;
          if(a.m>>k&1)a=-a;
          if(!e[k].p){e[k]=a;break;}
          a=a+-e[k];
       }
    }
    list(u,27);
 }
};
int main(int argc,char**argv){
 string id=argv[1];ifstream in("split"+id),pt("points"+id);
 in>>n>>r>>s;assert(in&&n>=1&&n<=17&&s>0&&s<=406&&r>0&&r<=s);
 for(int j=0;j<r+s;j++){
    string b;in>>b;assert(b.size()==784);
    for(int h=0;h<28;h++)for(int l=0;l<28;l++){
       int a=b[h*28+l]-48;assert(a>=0&&a<3);
       if(j<r&&h>=n)assert(!a);
       coeff[j][h].put(l,a);
    }
 }
 for(auto&w:dotrows)for(int i=0;i<28;i++){
    int x;pt>>x;assert(pt);w.put(i,(x%3+3)%3);
 }
 pow3[0]=1;for(int i=1;i<=17;i++)pow3[i]=3*pow3[i-1];
 for(int h=0;h<2;h++){
    int b=h?n/2:0,m=h?n-n/2:n/2;
    pre[h].resize(pow3[m]*r);
    for(int a=0;a<pow3[m];a++)for(int j=0;j<r;j++){
       T y;
       for(int t=a,k=b;t;t/=3,k++){
          if(t%3==1)y=y+coeff[j][k];if(t%3==2)y=y+-coeff[j][k];
       }
       pre[h][a*r+j]=y;
    }
 }
 #pragma omp parallel for schedule(dynamic,64)
 for(int i=0;i<pow3[n];i++){
    Search a{};a.go(i);
 }
 cout<<"end "<<id<<" "<<n<<" "<<r<<" "<<s<<" "<<candidates<<" "<<sols<<" "<<sizes<<endl;
}
