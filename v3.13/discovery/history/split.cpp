#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int pc(U x){return __builtin_popcountll(x);}
U low(U x){return x&-x;}
struct Req {U mask; int k;};
struct Node{
 U m; int cap;
};
vector<Req> base;
long long calls[8],steps[8],leaves[8],fails[8];
bool feasible(U full,int level);
bool split(U a,U b,U freebits,Node* arr,int n,int lvl){
 ++steps[lvl];
 U f=0,g=0; U choice=0;int best=100;
 for(int i=0;i<n;++i){
  auto [m,c]=arr[i];
  int r=c-pc(m&a),s=c-pc(m&b);
  if(min(r,s)<0)return false;
  U u=m&freebits;
  if(!u)continue;
  if(!r)g|=u;
  if(!s)f|=u;
  if(min(r,s)<best){choice=low(u);best=min(r,s);}
 }
 if(f&g)return false;
 if(f|g)return split(a|f,b|g,freebits^(f|g),arr,n,lvl);
 if(!freebits){
  ++leaves[lvl];
  return feasible(a,lvl+1)&&feasible(b,lvl+1);
 }
 if(!choice)choice=low(freebits);
 return split(a|choice,b,freebits^choice,arr,n,lvl)||split(a,b|choice,freebits^choice,arr,n,lvl);
}
bool feasible(U full,int level){
 ++calls[level];
 if(pc(full)<3)return true;
 Node arr[140];int n=0;
 for(auto [mask,k]:base){
  U m=mask&full;int z=pc(m);if(z<=1)continue;
  if(k<=level||z>(1<<(k-level)))return false;
  if(z>(1<<(k-level-1)))arr[n++]={m,1<<(k-level-1)};
 }
 U h=low(full);
 bool ok=split(h,0,full^h,arr,n,level);
 if(!ok)fails[level]++;
 return ok;
}
int main(){int n;while(cin>>n){base.resize(n);for(auto& x:base)cin>>x.mask>>x.k;
 auto st=clock();bool ok=feasible((1ULL<<45)-1,0);
 cout<<ok<<" "<<double(clock()-st)/CLOCKS_PER_SEC<<endl;
 for(int j=0;j<7;++j)cout<<"level "<<j<<" calls "<<calls[j]<<" branches "<<steps[j]<<" leaves "<<leaves[j]<<" fails "<<fails[j]<<endl;}}
