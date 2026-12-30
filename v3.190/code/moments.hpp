// Power means, centered substitutions and modular elimination.
// Compile one translation unit per executable, with assertions enabled.
#include <iostream>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cassert>
#include <array>
#include <vector>
#include <cstdint>
#include <map>
#include <string>
#include <cstdlib>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using U=uint64_t;using V=vector<int>;using VV=vector<V>;
#ifndef PRIME
#define PRIME 65521
#endif
const int P=PRIME, MAX=55;
int power(U a,int k){U b=1;for(;k;k/=2,a=a*a%P)if(k&1)b=b*a%P;return b;}
int choose[MAX+1][MAX+1];
VV parts;V wt;map<V,int> idx;
void gen(int n,V& t,int k=2){
 if(!n){idx[t]=parts.size();parts.push_back(t);return;}
 for(int a=k;a<=n;a++){t.push_back(a);gen(n-a,t,a);t.pop_back();}
}
int at(V v){sort(v.begin(),v.end());return idx.at(v);}
struct rule {int j,lin;vector<pair<int,int>> pairs,joins;};
vector<rule> rules;
struct tr {int pos;vector<pair<int,int>> terms;};
vector<tr> centers;
void init(int W){
 assert(W<=44 && (P==65521 || P==65519));
 for(int d=2;d*d<=P;d++)assert(P%d);
 for(int i=0;i<=W;i++){
    choose[i][0]=choose[i][i]=1;
    for(int h=1;h<i;h++)choose[i][h]=(choose[i-1][h]+choose[i-1][h-1])%P;
    V t;gen(i,t);wt.resize(parts.size(),i);
 }
 rules.resize(parts.size());
 for(int id=1;id<(int)parts.size();id++){
   const V& t=parts[id];V b=t;
#ifdef ALTERNATE
   int j=b.back()-1;b.pop_back();
#else
   int j=b.front()-1;b.erase(b.begin());
#endif
   auto add=[&](int a,int h=0){V v=b;if(a>=2)v.push_back(a);if(h>=2)v.push_back(h);return at(v);};
   rule &R=rules[id];R.j=j;R.lin=add(j);
   for(int k=1;k<=j/2;k++)R.pairs.emplace_back(add(k,j-k),2-(k+k==j));
   for(int k=0;k<(int)b.size();){int l=k+1;while(l<(int)b.size()&&b[l]==b[k])l++;
     V v=b;v[k]+=j;R.joins.emplace_back(at(v),(l-k)*b[k]);k=l;}
 }
 // Triangular substitution: convert one further copy on each sweep.
 for(int h=9;h>=2;h--){
   for(int a=1;a*h<=W;a++){
     for(int id=parts.size()-1;id>=1;id--){
       auto &t=parts[id];
       if(count(t.begin(),t.end(),h)<a)continue;
       V v=t;v.erase(find(v.begin(),v.end(),h));tr step;step.pos=id;
       for(int l=0;l<h;l++){
         if(l==1)continue;
         if(l>=2)v.push_back(l);
         int c=l?choose[h][l]:1-h;
         if((h-l)%2)c=-c;
         step.terms.emplace_back(at(v),(c+P)%P);
         if(l>=2)v.pop_back();
       }
       centers.push_back(move(step));
     }
   }
 }
}
int rankmod(const VV& ids,const V& f,int lim){
 int n=min(lim,(int)ids.size()),m=ids.front().size();
 vector<U> a(n*m);
 for(int i=0;i<n;i++)for(int j=0;j<m;j++)a[i*m+j]=f[ids[i][j]];
 int r=0;
 for(int j=0;j<m&&r<n;j++){
   int h=r;while(h<n&&a[h*m+j]%P==0)h++;if(h==n)continue;
   auto q=&a[r*m];auto z=&a[h*m];
   if(h!=r)for(int l=j;l<m;l++)swap(q[l],z[l]);
   U c=power(q[j]%P,P-2);
   for(int l=j+1;l<m;l++)q[l]=q[l]%P*c%P;
   for(int i=r+1;i<n;i++){
     auto b=&a[i*m];U d=P-b[j]%P;if(d==P)continue;
     for(int k=j+1;k<m;k++)b[k]+=q[k]*d;
   }
   r++;
 }
 return r;
}
struct triple{int e,m,q,i,j,k,r;};
V evalf(triple t,int W){
 int N=t.e*t.m,s=t.e+t.m,r=t.r;
 assert(N<10000 && s<=292 && r>=W && r<=921);
 int n=upper_bound(wt.begin(),wt.end(),min(W,r))-wt.begin();
 V f(parts.size());f[0]=1;
 int fall[MAX+1][MAX+1]={},inv[MAX+1]={},den[MAX+1]={};
 for(int w=0;w<=W;w++){fall[w][w]=1;for(int l=w-1;l>=0;l--)fall[w][l]=(U)fall[w-1][l]*(P+r-w+1)%P;den[w]=power(r-w+1,P-2);inv[w]=power(fall[w][0],P-2);}
 for(int id=1;id<n;id++){
  int w=wt[id]-1;auto &R=rules[id];
#ifdef ALTERNATE
  // Direct recurrence on normalized moments, largest part first.
  U v=U(f[R.lin])*(P+N+r-R.j*s);
  for(auto [a,b]:R.pairs)v+=U(f[a])*N*b;
  for(auto [a,b]:R.joins)v+=(P-f[a])*b;
  f[id]=(v%P)*den[w+1]%P;
#else
  // Store (r)_weight G, restoring suppressed parts of size one.
  auto lift=[&](int a){return (U)f[a]*fall[w][wt[a]]%P;};
  U v=lift(R.lin)*(P+N+r-R.j*s);
  for(auto [a,b]:R.pairs)v+=lift(a)*N*b;
  for(auto [a,b]:R.joins)v+=(P-f[a])*b;
  f[id]=v%P;
#endif
 }
 #ifndef ALTERNATE
 for(int id=1;id<n;id++)f[id]=(U)f[id]*inv[wt[id]]%P;
 #endif
 for(auto &op:centers){
    if(op.pos>=n)continue;
    U v=f[op.pos];for(auto [a,b]:op.terms)v+=(U)b*f[a];f[op.pos]=v%P;
 }
 return f;
}
VV matids(int w,int e,int extra){
 VV result;
 for(int i=0;wt[i]<=extra;i++){
    V row;
    for(int j=0;wt[j]<=w;j++)if(wt[j]==w&&parts[j].back()<=e){
       auto t=parts[i];t.insert(t.end(),parts[j].begin(),parts[j].end());
       row.push_back(at(t));
    }
    result.push_back(move(row));
 }
 return result;
}
