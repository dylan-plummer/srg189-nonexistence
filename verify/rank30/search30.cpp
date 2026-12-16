#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using i64=long long;
using Vec=array<int,30>;
// w/d = 2k x/d minus an odd integral vector.
// v starts in [-d,d), then visit subsets of inward-cost increments in units 4d.
// A shift beyond 2d in absolute value is possible in at most one coordinate.
struct Nbr{
 int d,t;Vec x;
 int k=0;Vec v{};
 vector<Vec>words;
 int pos[30]{},cost[30]{};
 i64 g=0,nn=0;
 void visit(int start,int length,int rc){
    if(!rc&&start==length){
        if(k*2==d)for(int j=0;j<30;j++)if(v[j]){if(v[j]<0)return;break;}
        i64 h=-g*d*v[0];
        for(int i=0;i<30;i++)h+=v[i]*x[i];
        if((h-nn)%(2*d*d)==0)words.push_back(v);
        return;
    }
    if(!rc)visit(length,length,0);
    for(int i=start;i<length;i++){
        if(cost[i]>rc)continue;
        int j=pos[i],old=v[j];
        v[j]=old>0?old-2*d:old+2*d;
        visit(i+1,length,rc-cost[i]);
        v[j]=old;
    }
 }
 // length 6 forbids a single coordinate >=3 but allows >2
 void scan(){
    int a=0;
    for(auto j:x)a+=j*j;
    assert(x[0]==1&&a%d==0&&(d%2||a%(2*d)==0));
    g=(d%2 ? (i64)(a/d)*(d+1)/2:a/(2*d)+t*d/2)%d;
    nn=a-2*g*d+g*g*d*d;
    assert(nn%(d*d)==0);
    for(k=1;k<=d/2;k++){
        int sum=0;
        for(int i=0;i<30;i++){
            int w=2*((k*x[i])%d)-d;
            sum+=w*w;v[i]=w;
        }
        if(sum>6*d*d)continue;
        int rc=6*d*d-sum;
        if(rc%(4*d))continue;
        rc/=4*d;
        int count=0;
        for(int i=0;i<30;i++)if(d-abs(v[i])<=rc){
            pos[count]=i;cost[count++]=d-abs(v[i]);
        }
        visit(0,count,rc);
        // allow the alternate sign at 0 and shifts increasing absolute value past 2d
        for(int i=0;i<30;i++)if(d+abs(v[i])<=rc){
            int h=v[i];v[i]+=h>0?2*d:-2*d;
            int w=-1;
            for(int j=0;j<count;j++)if(pos[j]==i){w=j;break;}
            assert(w!=-1);
            swap(pos[w],pos[count-1]);swap(cost[w],cost[count-1]);
            visit(0,count-1,rc-d-abs(h));
            swap(pos[w],pos[count-1]);swap(cost[w],cost[count-1]);
            v[i]=h;
        }
    }
 }
};
void pass(Nbr&x,int g){
 x.scan();
 if(x.words.size()>=2){
    #pragma omp critical
    {
     cout<<g<<" "<<x.d<<" "<<x.t<<" "<<x.words.size();
     for(int t:x.x)cout<<" "<<t;
     for(auto&v:x.words)for(int t:v)cout<<" "<<t;
     cout<<"\n";
    }
 }
}

int main(){
 vector<pair<int,Nbr>> A;int v[33];
 long count=0,hits=0,exc=0;ios::sync_with_stdio(false);cin.tie(nullptr);
 double start=omp_get_wtime();
 do{
    A.clear();
    while(A.size()<20000&&cin.read((char*)v,sizeof(v))){
       Nbr x;x.d=v[1];copy(v+2,v+32,x.x.begin());x.t=v[32];
       assert(x.d<=2000&&x.t<=1&&x.x[0]==1&&*max_element(x.x.begin(),x.x.end())<=x.d);
       A.emplace_back(v[0],x);
    }
    #pragma omp parallel for schedule(dynamic,64) reduction(+:hits,exc)
    for(int j=0;j<A.size();j++){
       auto&t=A[j];pass(t.second,t.first);int n=t.second.words.size();
       exc+=n>0;hits+=n>=2;
    }
    count+=A.size();
    if(!cin||count%10000000==0)cerr<<count<<" exceptional "<<exc<<" double "<<hits<<" time "<<omp_get_wtime()-start<<endl;
 }while(cin);
 assert(cin.eof()&&!cin.gcount());
}
