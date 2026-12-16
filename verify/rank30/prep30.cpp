#include<bits/stdc++.h>
#include<zlib.h>
using namespace std;
int main(int argc,char**argv){
 int big=atoi(argv[1]),line=0,cnt=0,h=0,w=0,z=0,e=0;double now=clock();
 gzFile f=gzopen(argv[2],"rb");assert(f);gzbuffer(f,1<<20);
 char s[3000000];
 while(gzgets(f,s,sizeof(s))){
   line++;const char*u=s;
   if(big){
    if(!strstr(s,"\"\""))continue;
    u=strrchr(s,'[');assert(u);u--;while(*u!='[')u--;
   }
   assert(strchr(s,10));
   auto get=[&](){while(*u&&(*u<'0'||*u>'9')){if(*u=='-')e++;u++;}assert(*u);int n=0;while(*u>='0'&&*u<='9')n=n*10+*u++-'0';return n;};
   int d=get();array<int,30>x;for(int&v:x)v=get();
   int t=get();
   assert(e==0&&x[0]==1&&d>=2&&d<=2000&&t<=1);
   assert(*max_element(x.begin(),x.end())<=d);
   assert(!strncmp(u,big?"]]":",",big?2:1));
   w=max(d,w);z+=t;
   fwrite(&line,4,1,stdout);fwrite(&d,4,1,stdout);fwrite(x.data(),4,30,stdout);fwrite(&t,4,1,stdout);
   cnt++;

 }
 assert(cnt==(big?616630:81706477));
 assert(gzeof(f)&&gzclose(f)==Z_OK);
 cerr<<"lines "<<line<<" count "<<cnt<<" maxd "<<w<<" t "<<z<<" neg "<<e<<endl;
}
