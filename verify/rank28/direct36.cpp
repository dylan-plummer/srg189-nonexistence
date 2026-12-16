// Optional independent replacement for the Fourier count in input 36.
// Precompute the ternary scalar products with all 7-coordinate halves.
// Compare the halves, read off the section, test the integer moments.
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
using namespace std;
constexpr int N=3360,n=28,b=2187,w=53;
using U=uint64_t;
U table[2][b][3][w];
int V[N][n],K[n][14],F[n][n];
int main(){
    ifstream pts("points36"),ker("ker36");
    for(auto &row:V)for(auto &x:row)pts>>x;
    for(auto &row:F)for(auto &x:row)pts>>x;
    for(auto &row:K)for(auto &x:row)ker>>x;
    assert(pts&&ker);
    for(int i=0;i<N;i++){
        int c[14]={};
        for(int j=0;j<n;j++)for(int a=0;a<14;a++)c[a]+=V[i][j]*K[j][a];
        for(int h=0;h<2;h++)for(int u=0;u<b;u++){
            int s=0;
            for(int t=u,j=7*h;t;t/=3,j++)s+=(t%3)*c[j];
            table[h][u][((h?-s:s)%3+3)%3][i/64]|=U(1)<<(i%64);
        }
    }
    long long cnt=0,first=0,second=0,third=0;
    #pragma omp parallel for reduction(+:cnt,first,second,third)
    for(int a=0;a<b;a++)for(int t=0;t<b;t++){
        U keep[w];int m=0;
        for(int j=0;j<w;j++){
            U y=0;
            for(int k=0;k<3;k++)y|=table[0][a][k][j]&table[1][t][k][j];
            keep[j]=y;m+=__builtin_popcountll(y);
        }
        if(m!=1092)continue;
        cnt++;
        int s[3]={};
        for(int j=0;j<w;j++)for(U z=keep[j];z;z&=z-1){
            auto v=V[64*j+__builtin_ctzll(z)];
            for(int k=0;k<3;k++)s[k]+=v[k]*v[k];
        }
        if(s[0]!=468*F[0][0])continue;
        first++;
        if(s[1]!=468*F[1][1])continue;
        second++;
        if(s[2]!=468*F[2][2])continue;
        third++;
        bool bad=false;
        for(int k=0;k<n&&!bad;k++)for(int l=k;l<n&&!bad;l++){
            long long u=0;
            for(int j=0;j<w;j++)for(U z=keep[j];z;z&=z-1){
                auto v=V[64*j+__builtin_ctzll(z)];
                u+=v[k]*v[l];
            }
            bad=u!=468*F[k][l];
        }
        assert(bad);
    }
    cout<<"Direct check 36 "<<cnt<<" "<<first<<" "<<second<<" "<<third<<" 0\n";
    assert(cnt==3149280&&first==413352&&second==15356&&third==252);
}
