// GST v3.39: BFS distance factors and exact visits to a signed local pair.
// Uses only posets.txt. No Python code, inversion formula or stored tables are read.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <sys/resource.h>
#include <vector>
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
using namespace std;
using V=vector<int>;using N=uint64_t;
struct Poset {
 int r,n;vector<V> before,link,parts,words,G;V type;vector<unsigned char>D;
 void build(){
  V used(n),w;
  function<void()> add=[&](){
   if(int(w.size())==n){words.push_back(w);return;}
   for(int i=0;i<n;i++)if(!used[i]&&all_of(before[i].begin(),before[i].end(),[&](int j){return used[j];})){
    used[i]=1;w.push_back(i);add();w.pop_back();used[i]=0;
   }
  };add();fill(used.begin(),used.end(),0);
  for(int i=0;i<n;i++)if(!used[i]){
   V a{i};used[i]=1;
   for(size_t k=0;k<a.size();k++)for(int j:link[a[k]])if(!used[j]){used[j]=1;a.push_back(j);}
   sort(a.begin(),a.end());parts.push_back(a);
  }
  int sz=words.size();G.resize(sz);type.resize(sz);map<V,int> ids;
  for(int i=0;i<sz;i++)ids[words[i]]=i;
  for(int i=0;i<sz;i++){
   V w=words[i];
   for(int j=1;j<n;j++){swap(w[j-1],w[j]);auto it=ids.find(w);if(it!=ids.end())G[i].push_back(it->second);swap(w[j-1],w[j]);}
   if(parts.size()==2)for(int k=0;k<2;k++){
    V a(w.begin(),w.begin()+parts[k].size());sort(a.begin(),a.end());if(a==parts[k])type[i]=k? -1:1;
   }
  }
  D.resize(sz*sz,255);
  for(int i=0;i<sz;i++){
   V queue{i};D[i*sz+i]=0;
   for(size_t k=0;k<queue.size();k++)for(int v:G[queue[k]])if(D[i*sz+v]==255){D[i*sz+v]=D[i*sz+queue[k]]+1;queue.push_back(v);}
   assert(int(queue.size())==sz);
  }
 }
 char sign(int i,int j)const{return type[i]*type[j]!=-1?'0':type[i]>0?'+':'-';}
};
using Poly=map<int,N>;
Poly mul(const Poly&a,const Poly&b){Poly c;for(auto [i,x]:a)for(auto [j,y]:b)c[i+j]+=x*y;return c;}
int main(int argc,char**argv){
 assert(argc==3);rlimit lim{27500000000ULL,27500000000ULL};assert(setrlimit(RLIMIT_AS,&lim)==0);
 ifstream in(argv[1]);assert(in);string dest=string(argv[2])+"/";
 ofstream factors(dest+"factors.csv"),joint(dest+"record15_joint.csv"),dist(dest+"distances.csv");
 factors<<"record,kind,distance,ordered_pairs\n";
 joint<<"internal,cross,ordered_pairs,minimum_signed_visit\n";
 dist<<"distance,L_or_R,D\n";
 int count;in>>count;N pairs=0,visits=0;map<int,Poly> internal;Poly full15;
 set<int> active{2,7,12,15,17};
 for(int k=0;k<count;k++){
  Poset p;int top,bottom,edges,canonical;in>>p.r>>top>>bottom>>p.n>>edges>>canonical;
  p.before.resize(p.n);p.link.resize(p.n);
  for(int j=0;j<edges;j++){int u,v;in>>u>>v;p.before[v].push_back(u);p.link[u].push_back(v);p.link[v].push_back(u);}
  if(!canonical||!active.count(p.r))continue;p.build();int n=p.words.size();pairs+=N(n)*n;
  map<V,int> ids;for(int i=0;i<n;i++)ids[p.words[i]]=i;
  V block(n);set<int> reps;
  for(int i=0;i<n;i++){
   V w;for(const V&part:p.parts)for(int e:p.words[i])if(find(part.begin(),part.end(),e)!=part.end())w.push_back(e);
   block[i]=ids.at(w);reps.insert(block[i]);
  }
  for(int i:reps)for(int j:reps)internal[p.r][p.D[i*n+j]]++;
  for(auto [d,c]:internal[p.r])factors<<p.r<<",internal,"<<d<<','<<c<<'\n';
  if(p.r!=15)continue;
  assert(n==1512&&reps.size()==12);
  vector<pair<int,int>> signed_pairs;
  for(int i=0;i<n;i++)if(p.type[i]==1)for(int j=0;j<n;j++)if(p.type[j]==-1)signed_pairs.push_back({i,j});
  assert(signed_pairs.size()==144);
  vector<V> to(n,V(144));
  for(int w=0;w<n;w++)for(int a=0;a<144;a++){
   auto [u,v]=signed_pairs[a];to[w][a]=p.D[w*n+u]+p.D[w*n+v];
  }
  map<pair<int,int>,N> counts;
  for(int w=0;w<n;w++)for(int z=0;z<n;z++){
   int E=p.D[block[w]*n+block[z]],X=int(p.D[w*n+z])-E;
   assert(X>=0&&X<=20);counts[{E,X}]++;full15[p.D[w*n+z]]++;
   int best=1000;for(int a=0;a<144;a++)best=min(best,to[w][a]+to[z][a]);
   assert(best==40+2*E);visits++;
  }
  for(auto [d,c]:full15)factors<<15<<",full,"<<d<<','<<c<<'\n';
  for(auto [ex,c]:counts)joint<<ex.first<<','<<ex.second<<','<<c<<','<<40+2*ex.first<<'\n';
 }
 Poly A{{0,1}};for(int r:{2,7,12,17})A=mul(A,internal.at(r));
 Poly same=mul(A,full15),opp=mul(A,internal.at(15)),L,D;
 for(auto [e,n]:same){L[2*e]=n;D[2*e]+=2*n;}
 for(auto [e,n]:opp)D[84+2*e]+=2*126ULL*126*n;
 N sumL=0,sumD=0;for(int d=0;d<=110;d++){dist<<d<<','<<L[d]<<','<<D[d]<<'\n';sumL+=L[d];sumD+=D[d];}
 assert(sumL==11851370496ULL&&sumD==47405481984ULL);
 assert(L[66]==128&&D[110]==2032128);
 cout<<"PASS "<<pairs<<" local ordered pairs by BFS; "<<visits
     <<" exact signed-visit minimizations over 144 pairs; distance factors and distributions\n";
}
