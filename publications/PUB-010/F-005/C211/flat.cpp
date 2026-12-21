// Direct 10^4 addresses, fixed knots from the first replay. No subset DP.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
using namespace std;
using L=long long; using Z=__int128;
string show(Z x){return x<10?string(1,char(48+x)):show(x/10)+char(48+x%10);}
struct Regions{L w[4]{},m[4]{};};
vector<Regions> grids[5]; int key[10000][5];
L eval(int j){
 L out[5][81],h[13];for(int i=0;i<13;i++)h[i]=(j==-2?600*i*i:j==-1?600*i:max(i*j-600,0));
 for(int x=0;x<5;x++) for(int k=0;k<81;k++){
  int a=k%3+1,b=k/3%3+1,c=k/9%3+1,d=k/27+1;int v[]={a,a+b,a+c,a+b+c};
  L mx=0;
  for(const auto &r:grids[x]){
   L base=0,delta=0;
   for(int i=0;i<4;i++){base+=h[v[i]]*r.w[i];delta=max(delta,(h[v[i]+d]-h[v[i]])*r.m[i]);}
   mx=max(mx,base+delta);
  }out[x][k]=mx;
 }
 L best=0;
 for(auto &q:key){L z=0;for(int x=0;x<5;x++)z+=out[x][q[x]];best=max(best,z);}return best;
}
int main(int argc,char**argv){
 assert(argc==2);ifstream ref(argv[1]);L g[2][591];for(auto &r:g)for(L &v:r)cin>>v;
 for(int i=0;i<10000;i++)for(int x=0;x<5;x++){
  int t=i;for(int m=1;m<=27;m*=3,t/=10)key[i][x]+=m*((t%10/5==(x>=3))+(t%5==x));}
 for(int n=1;n<=7308;n++){
  int mode;cin>>mode;L sum=0;
  for(auto &v:grids){
   int R,C;cin>>R>>C;assert(R>=2&&R<=4&&C>=4&&C<=6);
   vector<L>w(R*C);for(auto &z:w){cin>>z;assert(z>=0);sum+=z;}
   v.assign(R*C,Regions{});
   for(int k=0;k<R*C;k++)for(int i=0;i<R*C;i++){
    int t=(i/C==k/C)+2*(i%C==k%C);v[k].w[t]+=w[i];v[k].m[t]=max(v[k].m[t],w[i]);}
  }
  int id,s,t;string a,b;ref>>id>>s>>t>>a>>b;
  assert(cin&&ref&&id==n&&s==mode&&mode==(n<=7302?24:25)&&(t==1||t==5||t==20));
  assert(sum>999999999800LL&&sum<=1000000000001LL);
  Z V=0,D=Z(sum)*600*t*1000000000000000LL;L cache[601]={};for(int k=0;k<=600;k+=t)cache[k]=eval(k);
  for(int i=0;i<591;i++){int j=i+10,m=j%t;
   V+=Z(g[s-24][i])*(i<2?Z(t)*eval(i-2):Z(t-m)*cache[j-m]+(m?Z(m)*cache[j-m+t]:0));}
  assert(V<D&&a==show(V)&&b==show(D));
 }
 string x;assert(!(cin>>x)&&!(ref>>x));cout<<"PASS 7308 exact numerators and denominators; 10000 address tuples; no subset DP\n";
}
