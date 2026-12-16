// Exact lower bounds on the partial norm, in units of 10^-6
#include <cassert>
#include <iostream>
#include <fstream>
#include <cstdlib>
using namespace std;
using Z=__int128_t;
long long u[28][28],x[28];
void visit(int i,long long remaining,bool used){
    if (i<0) {assert(!used);return;}
    Z v=0, h=u[i][i], k=i?u[i-1][i-1]:1;
    for(int j=i+1;j<28;j++)v+=Z(x[j])*u[i][j];
    Z center=-v/h-((-v)%h<0);
    for(int s:{-1,1}){
        for(Z m=center+(s>0);;m+=s){
            assert(m<1000000&&m>-1000000);
            Z t=h*m+v;
            assert(t<(Z(1)<<52)&&t>-(Z(1)<<52));
            Z a=t*t*1000000/(h*k);
            if(a>remaining)break;
            x[i]=m;
            visit(i-1,remaining-a,used||m!=0);
        }
    }
}
int main(){
    for(int i=1;i<=38;i++)if(i!=34&&i!=35){
        ifstream f("ldl"+to_string(i));
        for(int j=0;j<28;j++)for(int k=j;k<28;k++){
            f>>u[j][k];assert(f&&abs(u[j][k])<1000000000000LL);
        }
        visit(27,2000000,false);
    }
    cout<<"All 36 lattices have minimum at least 3\n";
}
