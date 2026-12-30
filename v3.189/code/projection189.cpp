// Standalone check of the 813 projections. Uses only C++17.
#include <cassert>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <numeric>
using namespace std;
using word = uint64_t;
using row = vector<word>;
using mat = vector<row>;
const word p=65521;
word inv(word a) {
  word x=1;
  for(int i=p-2;i>0;i/=2,a=a*a%p)if(i&1)x=x*a%p;
  assert(x!=0);return x;
}
int rk(mat &A) { // sort pivots by columns, reduce only pivot rows and columns
  if(A.empty())return 0;
  int r=0,n=A.size(),w=A[0].size();
  assert(n<10000); // no more than n products of numbers <p accumulated in a word
  for(int j=0;j<w && r<n;j++){
    int s=r;
    while(s<n&&A[s][j]%p==0)++s;
    if(s==n)continue;
    swap(A[s],A[r]);auto &a=A[r];
    const word c=inv(a[j]%p);
    for(int k=j+1;k<w;k++)a[k]=a[k]%p*c%p;
    for(int t=r+1;t<n;t++){
      word d=A[t][j]%p;if(!d)continue;
      const word v=p-d;
      auto &b=A[t];
      for(int k=j+1;k<w;k++)b[k]+=a[k]*v;
    }
    ++r;
  }
  return r;
}
struct item { word id, cm, cq; };
void test(int e,int m,int q,int i,int j,int l,int n,int w,int rankA,int rankB){
  assert(gcd(e,m)==1&&q==(e-1-j)*m-(i+1)*e&&q>m&&l>=2&&l<=e);
  int W=q+5;assert(W<p);
  vector<vector<item>> F(W+1);
  F[0]={{0,1,1}};
  // Add variables in sorted order by the generalized binomial theorem.
  // Divide by the multiplicity of each newly appended part.
  vector<word> L(e+1),I(W+1);
  for(int h=1;h<=W;h++)I[h]=inv(h);
  word t=1;
  for(int h=l;h<=e;h++){L[h]=t;t*=1+W/h;}
  assert(t<=1ULL<<40);
  const word M=m*I[e]%p,Q=q*I[e]%p;
  auto visit=[&](auto&& self,int h,int a,int b,int z,item v)->void{
    for(int k=h;k<=e&&z+k<=W;k++){
      word d=I[k==h?b+1:1];
      item y={v.id+L[k],v.cm*(M+p-a)%p*d%p,v.cq*(Q+p-a)%p*d%p};
      F[z+k].push_back(y);
      self(self,k,a+1,k==h?b+1:1,z+k,y);
    }
  };
  visit(visit,l,0,0,0,{0,1,1});
  assert(int(F[W].size())==w);
  unordered_map<word,int> basis,gen;
  for(int a=0;a<w;a++)assert(basis.emplace(F[W][a].id,a).second);
  mat A; // transposed, one row per column. C5 inserted first
  for(int h=5;h>=1;--h){
    for(auto x:F[5-h]){
      row v(w);for(auto y:F[q+h])v[basis.at(x.id+y.id)]=y.cq; A.push_back(move(v));
    }
  }
  for(int h=1;h<e&&m+h<=W;h++){
    for(auto x:F[W-m-h]){
      assert(gen.emplace(x.id,A.size()).second);
      row v(w);for(auto y:F[m+h])v[basis.at(x.id+y.id)]=y.cm; A.push_back(move(v));
    }
  }
  assert(int(A.size())==n);
  mat B;
  for(int a=1;a<e;a++)for(int b=a+1;b<e;b++){
    int u=W-2*m-a-b;if(u<0) continue;
    for(auto x:F[u]){
      row v(n);
      for(auto y:F[m+a])v[gen.at(x.id+y.id)]=y.cm;
      for(auto y:F[m+b])v[gen.at(x.id+y.id)]=(p-y.cm)%p;
      assert(v[0]==0);
      row c(w);
      for(int h=0;h<n;h++)if(v[h])for(int g=0;g<w;g++)c[g]+=v[h]*A[h][g];
      for(auto y:c)assert(y%p==0);
      B.push_back(move(v));
    }
  }
  assert(rk(B)==rankB&&rk(A)==rankA&&rankA+rankB==n);
}
int main(){
  for(word i=2;i*i<=p;i++)assert(p%i!=0);
  int e,m,q,i,j,l,n,w,r,s,N=0,P=0,A=0;
  string line;getline(cin,line);
  while(cin>>e>>m>>q>>i>>j>>l>>n>>w>>r>>s){
    test(e,m,q,i,j,l,n,w,r,s);++N;P+=!i||!j;A+=s>0;
  }
  cout<<N<<" cases, "<<P<<" pure, "<<A<<" nontrivial relation matrices at "<<p<<endl;
  assert(N==813&&P==234&&A==222);
}
