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
int card(M s){return __builtin_popcountll(s);} M low(M s){return s&-s;}
int idx(M s){return __builtin_ctzll(s);} int beta(M s){return 32-__builtin_clz(card(s)-1);}
struct Counter{
 vector<M> req,marked; vector<pair<M,int>> bounds[7];M edges[7][45]={};
 vector<pair<M,K>> tags[7]; vector<M> twins[7]; unordered_map<M,Poly> cache[7];
 long long branches=0;bool canonical=true;
 void setup(){
  for(M m:req){int b=beta(m);for(int d=1;d<=b;d++)bounds[d].push_back({m,1<<(b-d)});
   for(M t=m;t;t^=low(t))edges[b][idx(t)]|=m^low(t);
  }
  for(int j=0;j<int(marked.size());j++)tags[beta(marked[j])].push_back({marked[j],K(1)<<j});
  for(int d=1;d<=6;d++){
   map<vector<int>,M> classes;
   for(int i=0;i<45;i++){
    vector<int> sig;
    for(auto [m,c]:bounds[d])sig.push_back(bool(m&(M(1)<<i)));
    for(M m:marked)if(beta(m)>=d)sig.push_back(bool(m&(M(1)<<i)));
    classes[sig]|=M(1)<<i;
   }
   for(auto &[s,m]:classes)if(card(m)>1)twins[d].push_back(m);
  }
 }
 M canon(int d,M s){if(canonical)for(M m:twins[d]){int n=card(m&s);s&=~m;while(n--){s|=low(m);m^=low(m);}}return s;}
 K tag(int d,M a,M b){K t=0;for(auto [m,k]:tags[d])if(card(m&a)>1||card(m&b)>1)t|=k;return t;}
 template<class F>void partitions(int d,M s,F visit){
  vector<pair<M,M>> comps;
  for(M rest=s;rest;){
   M a=low(rest),b=0,fr=a;
   while(fr){M p=low(fr);fr^=p;M adj=edges[d][idx(p)]&s;bool left=bool(a&p);
    if(adj&(left?a:b))return;
    fr|=adj&~(a|b);(left?b:a)|=adj;
   }
   comps.push_back({a,b});rest&=~(a|b);
  }
  vector<pair<M,int>> tests;for(auto [m,c]:bounds[d])if(c>1&&card(m&s)>c)tests.push_back({m&s,c});
  auto score=[&](auto p){int n=50*card(p.first|p.second);for(auto [m,c]:tests)n+=card((p.first|p.second)&m);return n;};
  stable_sort(comps.begin(),comps.end(),[&](auto a,auto b){return score(a)>score(b);});
  vector<vector<pair<M,int>>> at(comps.size());
  for(auto [m,c]:tests){int j=int(comps.size())-1;while(!((comps[j].first|comps[j].second)&m))j--;at[j].push_back({m,c});}
  auto walk=[&](auto&& self,int j,M a,M b)->void{
   for(auto [m,c]:at[j-1])if(card(m&a)>c||card(m&b)>c)return;
   if(j==int(comps.size())){branches++;visit(a,b);return;}
   auto [x,y]=comps[j];self(self,j+1,a|x,b|y);self(self,j+1,a|y,b|x);
  };
  walk(walk,1,comps[0].first,comps[0].second);
 }
 int labels[45]={};
 void select(int d,M s,K target,mpz_class pos){
  auto available=solve(d,s);auto at=available.find(target);
  assert(at!=available.end()&&pos>=0&&pos<at->second);
  if(!s){assert(target==0&&pos==0);return;}
  if(card(s)==1){assert(target==0);labels[idx(s)]|=int(pos.get_ui())<<(d-1);return;}
  bool found=false;
  partitions(d,s,[&](M aa,M bb){
   if(found)return;
   for(int flip=0;flip<2&&!found;flip++){
    M a=flip?bb:aa,b=flip?aa:bb;auto pa=solve(d+1,a),pb=solve(d+1,b);K t=tag(d,a,b);
    for(auto &[i,u]:pa){if(found)break;for(auto &[j,v]:pb){
     if((t|i|j)!=target)continue;mpz_class n=u*v;
     if(pos>=n){pos-=n;continue;}
     for(M bits=b;bits;bits^=low(bits))labels[idx(bits)]|=1<<(d-1);
     select(d+1,a,i,pos/v);select(d+1,b,j,pos%v);found=true;break;
    }}
   }
  });
  assert(found);
 }
 Poly solve(int d,M s){
  if(!s)return {{0,1}};
  if(card(s)==1)return {{0,mpz_class(1)<<(7-d)}};
  assert(d<=6);s=canon(d,s);auto &mem=cache[d];if(auto it=mem.find(s);it!=mem.end())return it->second;
  Poly result;
  partitions(d,s,[&](M a,M b){auto pa=solve(d+1,a);if(pa.empty())return;auto pb=solve(d+1,b);K t=tag(d,a,b);
   for(auto &[i,u]:pa)for(auto &[j,v]:pb)result[t|i|j]+=u*v;
  });
  for(auto &[k,v]:result)v*=2;
  mem.emplace(s,result);return result;
 }
};
int main(int argc,char**argv){
#ifdef NDEBUG
#error Assertions must remain enabled.
#endif
rlimit lim{27500000000ULL,27500000000ULL};if(setrlimit(RLIMIT_AS,&lim))return 1;
 string mode=argc==2?argv[1]:"";
 assert(mode.empty()||mode=="--no-canonical"||mode=="--witnesses"||mode=="--select");
 int id,n,k;while(cin>>id>>n>>k){assert(n>0&&n<=140&&k>=0&&k<=31);Counter c;c.canonical=mode!="--no-canonical";
 c.req.resize(n);c.marked.resize(k);for(M &m:c.req){cin>>m;assert(card(m)>1&&!(m&~X));}for(M &m:c.marked){cin>>m;assert(card(m)>1&&!(m&~X));}
 assert(find(c.req.begin(),c.req.end(),X)!=c.req.end());c.setup();auto p=c.solve(1,X);
 if(mode=="--select"){
  K target;mpz_class pos;cin>>target>>pos;c.select(1,X,target,pos);cout<<"LABEL "<<id<<" "<<target;
  for(int v:c.labels)cout<<" "<<v;cout<<endl;continue;
 }
 cout<<"BEGIN "<<id<<" "<<p.size()<<" "<<c.branches<<endl;
 for(auto &[m,v]:p){
  cout<<m<<" "<<v;
  if(mode=="--witnesses"){
   fill(begin(c.labels),end(c.labels),0);c.select(1,X,m,0);
   for(int x:c.labels)cout<<" "<<x;
  }
  cout<<"\n";
 }
 cout<<"END "<<id<<endl;
 }}
