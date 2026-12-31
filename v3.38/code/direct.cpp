// GST v3.38: exhaustive local graphs and threshold connectivity certificates.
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
 array<N,4> audit(char condition,ofstream&out)const{
  int sz=words.size(),low=100,high=0;N minimum=0,total=0,desc=0;
  auto allow=[&](int x){return condition=='*'||sign(x/sz,x%sz)==condition;};
  for(int x=0;x<sz*sz;x++)if(allow(x)){low=min(low,int(D[x]));high=max(high,int(D[x]));total++;}
  for(int x=0;x<sz*sz;x++)if(allow(x)){
   if(D[x]==low){minimum++;continue;}
   bool ok=false;int i=x/sz,j=x%sz;
   for(int v:G[i])if(allow(v*sz+j)&&D[v*sz+j]+1==D[x])ok=true;
   for(int v:G[j])if(allow(i*sz+v)&&D[i*sz+v]+1==D[x])ok=true;
   assert(ok);desc++;
  }
  // The minimum + one sublevel must be connected. Every higher state descends to it.
  vector<bool> seen(sz*sz);V queue;N level=0;
  for(int x=0;x<sz*sz;x++)if(allow(x)&&D[x]<=low+1){level++;if(queue.empty()){queue.push_back(x);seen[x]=true;}}
  for(size_t k=0;k<queue.size();k++){
   int x=queue[k],i=x/sz,j=x%sz;
   auto visit=[&](int y){if(!seen[y]&&allow(y)&&D[y]<=low+1){seen[y]=true;queue.push_back(y);}};
   for(int v:G[i])visit(v*sz+j);for(int v:G[j])visit(i*sz+v);
  }
  assert(queue.size()==level && desc+minimum==total);
  out<<r<<','<<condition<<','<<low<<','<<high<<','<<minimum<<','<<level<<','<<total<<','<<desc<<'\n';
  return {N(low),minimum,total,level};
 }
};
int main(int argc,char**argv){
 assert(argc==3);rlimit lim{27500000000ULL,27500000000ULL};assert(setrlimit(RLIMIT_AS,&lim)==0);
 ifstream f(argv[1]);assert(f);string dest=string(argv[2])+"/";
 ofstream out(dest+"local_audit.csv");out<<"record,condition,min_cost,max_cost,min_pairs,sublevel_vertices,total_pairs,descent_checks\n";
 int count;f>>count;assert(count==12);N ordered=0,descent=0;map<pair<int,char>,array<N,4>> a;
 set<int> active{2,7,12,15,17};
 for(int k=0;k<count;k++){
  Poset p;int top,bottom,edges,canonical;f>>p.r>>top>>bottom>>p.n>>edges>>canonical;p.before.resize(p.n);p.link.resize(p.n);
  for(int j=0;j<edges;j++){int u,v;f>>u>>v;p.before[v].push_back(u);p.link[u].push_back(v);p.link[v].push_back(u);}
  if(!canonical||!active.count(p.r))continue;p.build();ordered+=p.words.size()*p.words.size();
  for(char c:string("*+-")){if(c!='*'&&p.parts.size()!=2)continue;auto v=p.audit(c,out);a[{p.r,c}]=v;descent+=v[2]-v[1];}
 }
 map<char,vector<string>> patterns{{'L',{"+*+","+-*"}},{'R',{"-*-","-+*"}},{'D',{"+*+","+-*","-*-","-+*","*++","*--"}}};
 V records{7,15,17};
 auto minimum=[&](const string&p){int low=0;for(int j=0;j<3;j++)low+=a.at({records[j],p[j]})[0];return low;};
 auto vertices=[&](const string&p){N n=a.at({2,'*'})[1]*a.at({12,'*'})[1];for(int j=0;j<3;j++)n*=a.at({records[j],p[j]})[1];return n;};
 ofstream components(dest+"components.csv");components<<"budget,L,R,D\n";
 for(int b=0;b<=56;b++){
  components<<b;
  for(char cls:string("LRD")){
   vector<string>p;for(auto s:patterns[cls])if(minimum(s)<=b)p.push_back(s);
   int n=p.size();V parent(n);iota(parent.begin(),parent.end(),0);
   function<int(int)> find=[&](int i){return parent[i]==i?i:parent[i]=find(parent[i]);};
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    string both=p[i];bool ok=true;
    for(int k=0;k<3;k++)if(both[k]=='*')both[k]=p[j][k];else if(p[j][k]!='*'&&both[k]!=p[j][k])ok=false;
    if(ok&&minimum(both)<=b)parent[find(i)]=find(j);
   }
   map<int,V> groups;for(int i=0;i<n;i++)groups[find(i)].push_back(i);
   N result=0;for(auto [key,g]:groups)result+=g.size()==1&&minimum(p[g[0]])==b?vertices(p[g[0]]):1;
   components<<','<<result;
  }components<<'\n';
 }
 cout<<"PASS "<<ordered<<" ordered local pairs by BFS; "<<descent<<" strict descent checks; 11 minimum-plus-one sublevels connected; 57 budget rows\n";
}
