#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using vec=array<int,30>;
using l=long long;
l dot(const vec&a,const vec&b){
 l sum=0;
 for(int i=0;i<30;i++)sum+=a[i]*b[i];
 return sum;
}
// Coordinates of vectors in the neighbour are multiplied by d.
// w and z are distinct characteristic lines, e and f their half-sum and half-difference.
struct Search{
 int line,d,t,n;
 vec x,z,w,e,f,v;
 int dd; l g;
 vector<vec> pts[2];
 int cost[120],id[120],val[120];
 void hit(){
    if((dot(v,x)-g*d*v[0])%dd!=0)return;
    l a=dot(v,e),b=dot(v,f);
    for(int j=0;j<2;j++){
       if(a==dd&&b==0)pts[j].push_back(v);
       swap(a,b);
    }
 }
 void rec(int start,int rc,int count){
    if(rc==0)hit();
    for(int i=start;i<count;i++)if(cost[i]<=rc){
       int j=id[i],k=i+1,old=v[j];
       while(k<count&&id[k]==j)k++;
       v[j]=val[i];rec(k,rc-cost[i],count);v[j]=old;
    }
 }
 void gen(){
   dd=d*d;
   assert(dot(w,z)==0&&dot(w,w)==6*dd&&dot(z,z)==6*dd);
   for(int i=0;i<30;i++){e[i]=(w[i]+z[i])/2;f[i]=(w[i]-z[i])/2;}
   int a=dot(x,x);assert(d<=2000&&a%d==0);
   g=(d%2 ? (l)(a/d)*(d+1)/2:a/(2*d)+t*d/2)%d;
   for(int k=0;k<d;k++){
      int rc=3*dd;
      for(int i=0;i<30;i++){
          int h=k*x[i]%d;
          v[i]=h>d/2?h-d:h;rc-=v[i]*v[i];
      }
      if(rc<0)continue;
      int count=0;
      for(int i=0;i<30;i++)for(int j=-2;j<=2;j++)if(j){
         int y=v[i]+d*j,r=y*y-v[i]*v[i];
         if(r<=rc){id[count]=i;val[count]=y;cost[count++]=r;}
      }
      rec(0,rc,count);
   }
 }
 vector<vector<int>>B;
 // Propagate 3*w_i + sum_{j in B[i]} w_j = 3.
 int propagate(int*L){
    bool change=true;
    while(change){
     change=false;
     for(int i=0;i<B.size();i++){
       int yes=0,unk=0;
       for(int j:B[i]){yes+=L[j]==1;unk+=L[j]<0;}
       if(L[i]==-1){
          if(yes){L[i]=0;change=true;}
          else if(unk<3){L[i]=1;change=true;}
          else continue;
       }
       int a=(1-L[i])*3-yes;
       if(a<0||a>unk)return 0;
       if(unk&&(a==0||a==unk)){
          change=true;
          for(int j:B[i])if(L[j]==-1)L[j]=a>0;
       }
     }
    }
    return 1;
 }
 int nodes=0;
 bool branch(int*L,int depth=0){
    nodes++;
    if(!propagate(L))return false;
    int k=-1;
    for(int i=0;i<B.size();i++)if(L[i]==-1&&(k<0||B[i].size()>B[k].size()))k=i;
    if(k<0||nodes>50000)return true;
    int D[315];copy(L,L+315,D);
    D[k]=1;L[k]=0;
    return branch(D,depth+1)||branch(L,depth+1);
 }

 // Additional necessary equations over F_101 for the unresolved cases.
 // H = 3 times the centered Gram. A selected set has H w = 0
 // and (H entrywise squared) w = 432 times the all-ones vector.
 bool inconsistent(int u){
    constexpr int p=101;
    int M[945][316]={};
    for(int i=0;i<315;i++){
       M[i][315]=432%p;M[i+630][315]=3;
       for(int j=0;j<315;j++){
          int h=3*(dot(pts[u][i],pts[u][j])/dd)-1;
          M[i][j]=h*h;M[i+315][j]=(h+p)%p;
          M[i+630][j]=3*(i==j)+(h==-4);
       }
    }
    int r=0;
    for(int j=0;j<315;j++){
       int i=r;
       while(i<945&&!M[i][j])i++;
       if(i==945)continue;
       swap(M[r],M[i]);int k=1;
       while(M[r][j]*k%p!=1)k++;
       for(int c=j;c<316;c++)M[r][c]=M[r][c]*k%p;
       for(i=r+1;i<945;i++)if(M[i][j]){
          int x=p-M[i][j];
          for(int c=j;c<316;c++)M[i][c]=(M[i][c]+x*M[r][c])%p;
       }
       r++;
    }
    for(int i=r;i<945;i++)if(M[i][315])return true;
    return false;
 }
 pair<int,int> check(int u){
   auto&P=pts[u];int N=P.size();if(N!=315)return {N,-1};
   B.assign(N,{});
   for(int i=0;i<N;i++)for(int j=0;j<i;j++){
      auto h=dot(P[i],P[j]);
      assert(h==0||h==dd||h==-dd);
      if(h>=0)continue;
      B[i].push_back(j);B[j].push_back(i);
   }
   int L[315];fill(L,L+315,-1);
   nodes=0;
   if(!branch(L))return{0,nodes};
   return{inconsistent(u)?1:2,nodes};
 }
};
int main(int argc,char**argv){
 vector<Search>A;
 Search a;
 while(cin>>a.line>>a.d>>a.t>>a.n){
    assert(a.n==2);
    for(auto*v:{&a.x,&a.w,&a.z})for(int& t:*v)cin>>t;
    assert(cin);
    A.push_back(a);
 }
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<A.size();j++){
   auto&b=A[j];b.gen();auto x=b.check(0),y=b.check(1);
   for(auto&v:b.pts)vector<vec>().swap(v);
   vector<vector<int>>().swap(b.B);
   assert((x.first==0||x.first==1)&&(y.first==0||y.first==1));
   #pragma omp critical
   cout<<b.line<<" "<<x.first<<" "<<x.second<<" "<<y.first<<" "<<y.second<<"\n";
 }
}
