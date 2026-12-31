// Direct four-color assignments and exhaustive cut assignments, C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using T = array<int,5>;
constexpr int W=43;
struct Capacity {
 int total; vector<int64_t> prefix; vector<array<int,5>> sparse;
 int id(int a,int c,int b) const {return (a*W+c)*W+b;}
 Capacity(vector<int> h):total(0),prefix(W*W*W,0) {
  for(int x:h)total+=x;
  uint32_t end=1u<<(2*h.size());
  for(uint32_t code=0;code<end;code++){
   uint32_t z=code;array<int,4> q{};
   for(int x:h){q[z&3]+=x;z>>=2;}
   prefix[id(q[0]+q[1],q[0]+1,q[2]+1)]++;
  }
  for(int a=0;a<=total;a++)for(int c=0;c<=a;c++)for(int b=0;b<=total-a;b++){
   auto n=prefix[id(a,c+1,b+1)];
   if(n)sparse.push_back({c,a-c,b,total-a-b,int(n)});
  }
  for(int a=0;a<=total;a++)for(int c=1;c<W;c++)for(int b=1;b<W;b++)
   prefix[id(a,c,b)]+=prefix[id(a,c-1,b)]+prefix[id(a,c,b-1)]-prefix[id(a,c-1,b-1)];
 }
 int64_t count(T t) const {
  auto [a,b,c,e,f]=t;
  if(*min_element(t.begin(),t.end())<0||a>total||c+f>a||b+e>total-a)return 0;
  int C=a-f+1,B=total-a-e+1;
  return prefix[id(a,C,B)]-prefix[id(a,c,B)]-prefix[id(a,C,b)]+prefix[id(a,c,b)];
 }
};
struct Mark{int x,y;T counts;};
bool zero(T t){auto [a,b,c,e,f]=t;return (a==4&&b==0&&e==0&&(c==0||f==0))||(a==0&&c==0&&f==0&&(b==0||e==0));}
array<set<T>,2> kernels(){
 vector<Mark>S;
 for(int x=0;x<=6;x++)for(int y=0;y<=5;y++)
  if((x<=2&&y>=3)||(x>=4&&y<=2))
   S.push_back({x,y,{int(x<=2),int(x==5&&y==1),int((x==1||x==2)&&y==4),int(x==6&&y==0),int(x==0&&y==5)}});
 assert(S.size()==18);array<set<T>,2> result;
 array<array<int,4>,2> words={array<int,4>{0,1,2,3},array<int,4>{1,2,3,0}};
 for(auto z:S)for(auto u:S)for(auto v:S)for(auto w:S){
  array<Mark,4> m={z,u,v,w};
  if(u.x>v.x||u.y>v.y||u.x>w.x||u.y>w.y)continue;
  T t{};for(auto s:m)for(int k=0;k<5;k++)t[k]+=s.counts[k];
  if(zero(t))continue;
  for(int direction=0;direction<2;direction++){
   auto first=words[direction],second=words[1-direction];bool ok=true;
   for(int k=0;k<3;k++)ok&=m[first[k]].x<=m[first[k+1]].x&&m[second[k]].y<=m[second[k+1]].y;
   if(ok)result[direction].insert(t);
  }
 }
 assert(result[0].size()==27&&result[1].size()==27);return result;
}
int main(int argc,char**argv){
 assert(argc==4);
 Capacity full({4,4,7,4,2,9,2,7,2}),rest({4,7,4,2,9,2,7,2});auto Q=kernels();
 ofstream counts(argv[1]),coeff(argv[2]),local(argv[3]);assert(counts&&coeff&&local);
 counts<<"a,b,c,e,f,matching,forward,reverse\n";int rows=0;
 for(int a=0;a<=41;a++)for(int b=0;b<=41-a;b++)for(int c=0;c<=a;c++)for(int e=0;e<=41-a-b;e++)for(int f=0;f<=a-c;f++){
  if(2*b<a+e+2||2*c<42-a+f)continue;
  T t={a,b,c,e,f};array<int64_t,2> n{};
  for(int d=0;d<2;d++)for(auto q:Q[d]){T r;for(int k=0;k<5;k++)r[k]=t[k]-q[k];n[d]+=rest.count(r);}
  counts<<a<<","<<b<<","<<c<<","<<e<<","<<f<<","<<full.count(t)<<","<<n[0]<<","<<n[1]<<"\n";rows++;
 }
 coeff<<"height,C,F,B,E,multiplicity\n";
 for(const auto* p:{&full,&rest})for(auto q:p->sparse){coeff<<p->total;for(int x:q)coeff<<","<<x;coeff<<"\n";}
 local<<"direction,a,b,c,e,f\n";for(int d=0;d<2;d++)for(auto q:Q[d]){local<<d;for(int x:q)local<<","<<x;local<<"\n";}
 assert(rows==12656&&counts&&coeff&&local);
 cout<<"PASS "<<rows<<" profiles; 327680 labeled assignments; "<<full.sparse.size()<<" and "<<rest.sparse.size()<<" capacity vectors; two 27-option kernels\n";
}
