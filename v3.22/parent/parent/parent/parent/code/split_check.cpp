// A second implementation: assign states to binary children individually.
#include <gmpxx.h>
#include <sys/resource.h>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>
using namespace std;
using M=uint64_t;using K=uint32_t;using Poly=map<K,mpz_class>;
const M X=(M(1)<<45)-1;
int pc(M s){return __builtin_popcountll(s);}int depth(M s){return 32-__builtin_clz(pc(s)-1);}
struct Layer{
 vector<pair<M,int>> cons[45];vector<int> order;vector<M> twins;unordered_map<M,Poly> cache;
};
struct Split{
 Layer lev[7];vector<M> req,marks;vector<pair<M,K>> flags[7];long long leaves=0;
 void init(){
  for(int i=0;i<int(marks.size());i++)flags[depth(marks[i])].push_back({marks[i],K(1)<<i});
  for(int d=1;d<=6;d++){
   vector<M> classes{X};
   auto refine=[&](M m){int n=classes.size();for(int i=0;i<n;i++)if((classes[i]&m)&&(classes[i]&~m)){classes.push_back(classes[i]&m);classes[i]&=~m;}};
   for(M m:req)if(depth(m)>=d){int cap=1<<(depth(m)-d);refine(m);for(int i=0;i<45;i++)if(m>>i&1)lev[d].cons[i].push_back({m,cap});}
   for(M m:marks)if(depth(m)>=d)refine(m);
   for(M m:classes)if(pc(m)>1)lev[d].twins.push_back(m);
   for(int i=0;i<45;i++){lev[d].order.push_back(i);auto &v=lev[d].cons[i];stable_sort(v.begin(),v.end(),[](auto a,auto b){return a.second<b.second;});}
   auto score=[&](int i){int n=0;for(auto [m,c]:lev[d].cons[i])n+=32/c;return n;};
   stable_sort(lev[d].order.begin(),lev[d].order.end(),[&](int a,int b){return score(a)>score(b);});
  }
 }
 Poly count(int d,M s){
  if(!s)return {{0,1}};if(pc(s)==1)return {{0,mpz_class(1)<<(7-d)}};assert(d<=6);
  auto &l=lev[d];for(M m:l.twins){int n=pc(s&m);s&=~m;while(n--){M v=m&-m;s|=v;m^=v;}}
  if(auto it=l.cache.find(s);it!=l.cache.end())return it->second;
  vector<int> order;for(int i:l.order)if(s>>i&1)order.push_back(i);
  Poly ans;
  auto visit=[&](auto&& self,int i,M a,M b)->void{
   if(i==int(order.size())){
    leaves++;auto left=count(d+1,a);if(left.empty())return;auto right=count(d+1,b);
    K mask=0;for(auto [m,f]:flags[d])if(pc(m&a)>1||pc(m&b)>1)mask|=f;
    for(auto &[x,u]:left)for(auto &[y,v]:right)ans[mask|x|y]+=u*v;
    return;
   }
   int v=order[i];bool ca=true,cb=true;
   for(auto [m,c]:l.cons[v]){if(pc(a&m)>=c)ca=false;if(pc(b&m)>=c)cb=false;if(!ca&&!cb)return;}
   if(ca)self(self,i+1,a|(M(1)<<v),b);if(cb)self(self,i+1,a,b|(M(1)<<v));
  };
  visit(visit,1,M(1)<<order[0],0);for(auto &[m,n]:ans)n*=2;l.cache.emplace(s,ans);return ans;
 }
};
int main(){
#ifdef NDEBUG
#error Assertions must remain enabled.
#endif
 rlimit lim{27500000000ULL,27500000000ULL};if(setrlimit(RLIMIT_AS,&lim))return 1;
 int id,n,k;while(cin>>id>>n>>k){assert(n>0&&n<=140&&k>=0&&k<=31);Split t;t.req.resize(n);t.marks.resize(k);
 for(M &m:t.req){cin>>m;assert(pc(m)>1&&!(m&~X));}for(M &m:t.marks){cin>>m;assert(pc(m)>1&&!(m&~X));}
 assert(find(t.req.begin(),t.req.end(),X)!=t.req.end());t.init();auto p=t.count(1,X);
 cout<<"BEGIN "<<id<<" "<<p.size()<<" "<<t.leaves<<"\n";for(auto &[m,n]:p)cout<<m<<" "<<n<<"\n";cout<<"END "<<id<<endl;
 }
}
