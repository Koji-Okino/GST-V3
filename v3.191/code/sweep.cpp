#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#include <utility>
using namespace std;
using Z=int64_t;
using P=string; // ascending multiset of parts stored in single bytes
#ifndef PRIME
#define PRIME 65537
#endif
constexpr Z p=PRIME;
int mod(Z v){auto z=v%p; return z<0?z+p:z;}
int inv[p]={};
int weight(const P&t){return accumulate(t.begin(),t.end(),0);}
struct Step{int w,h,u,v,first,last;};
struct Op{
  int id;
  int16_t a,b;
  Op(int k,int x,int y): id(k),a(x),b(y) {assert(a==x && b==y);}
}; // a+b*N
vector<Step> steps={{}};
vector<Op> ops;
unordered_map<P,int> idx={{"",0}};
// Derivation. In [1, p.9] take v_i=u_i-T and use
// E_h(v_i)=v_i(v_i-x)^h, i.e. sum_{t=0}^h binom(h,t)(-x)^(h-t) Delta_t.
// Apply the shifted derivation identity to each product of the binomial factor with F.
// Differentiating the factors gives -h(y_h+x y_{h-1}) in total.
// The convolution comes from the divided difference of v(v-x)^h.
// Thus L(E_h F)=L(K_h F), where
// K_h=(r-N)y_h-h(s-1)(y_h+x y_{h-1})
//     +N(sum_{a=0}^h y_a y_{h-a} + x sum_{a=0}^{h-1} y_a y_{h-1-a}).
// Use F=x^(r-w+1)B, w=h+1+wt(B), and E_h x=y_{h+1}+x y_h.
// E_h y_l=l(y_{l+h}+x y_{l+h-1}-y_{l-1}(y_{h+1}+x y_h)).
// Solve for (r-w+1)G(y_{h+1}B). Suppress padding powers of x.
// All remaining terms have lower weight. Record u,v for the two
// linear terms y_h B,y_{h-1} B and store the other terms as ops.
int moment(P t){
  sort(t.begin(),t.end());
  auto got=idx.find(t);if(got!=idx.end())return got->second;
  int w=weight(t), h=t.front()-1;t.erase(t.begin());
  assert(2<=w && w<=80);
  vector<Op> terms;
  auto add=[&](int a,int b,P rest, int y=0,int z=0){
      if(y==1||z==1)return;
      if(y)rest+=char(y);
      if(z)rest+=char(z);
      terms.push_back({moment(rest),a,b});
  };
  int u=h==1?-1:moment(t+char(h)),v=h==2?-1:h==1?moment(t):moment(t+char(h-1));
  for(int a=1;a<=h/2;a++)add(0,1+(2*a!=h),t,a,h-a);
  for(int a=0;a<=(h-1)/2;a++)add(0,1+(2*a!=h-1),t,a,h-1-a);
  for(int i=0,n=t.size(),j;i<n;i=j){
     int l=t[i];for(j=i+1;j<n&&t[j]==l;j++);
     P b=t;b.erase(i,1);int a=(j-i)*l;
     add(a,0,b,l-1,h+1);add(a,0,b,l-1,h);
     add(-a,0,b,l+h);add(-a,0,b,l+h-1);
  }
  int start=ops.size();
  ops.insert(ops.end(),terms.begin(),terms.end());
  int pos=steps.size();steps.push_back({w,h,u,v,start,(int)ops.size()});
  idx[t.insert(0,1,char(h+1))]=pos; return pos;
}
struct Case {int e,m,q,i,j,k,r;string test;int a,b,c,d;};
vector<int> eval(Case C){
   // w<=80, N<3200, s<=120. The sum of absolute recurrence
   // coefficients is < 2300000. Even multiplying by the inverse
   // before reducing costs less than 2300000 * 65536^2.
   Z N=C.e*C.m,s=C.e+C.m; assert(N<3200 && s<=120);
   vector<int> f(steps.size());f[0]=1;
   for(int i=1;i<(int)f.size();i++){
      auto [w,h,u,v,start,end]=steps[i];
      assert(w<=C.r);
      Z val=(u<0?0:(N+w-h-1-h*(s-2))*f[u])-(v<0?0:h*(s-1)*f[v]);
      for(int j=start;j<end;j++)val+=f[ops[j].id]*(ops[j].a+N*ops[j].b);
      f[i]=mod(val*inv[C.r-w+1]);
   }
   return f;
}
vector<P> parts(int w,int mx){
   if(!w)return {""};
   vector<P> out;
   for(int i=2;i<=min(mx,w);i++)for(auto b:parts(w-i,i))out.push_back(b+char(i));
   return out;
}
// Columns of weight n use implicit powers of x. Rows below have exact
// complementary weight r-n as in [1, (6)]. No row padding is allowed.
vector<P> upto(int w){
   vector<P> out;
   for(int i=0;i<=w;i++)for(auto b:parts(i,i))out.push_back(b);
   return out;
}
using Mat=vector<vector<int>>;
Mat prepare(vector<P> rows,vector<P> cols){
   Mat A;
   for(auto r:rows){
      vector<int> line;
      for(auto c:cols)line.push_back(moment(c+r));
      A.push_back(line);
   }
   return A;
}
// Process one row at a time and pivot on columns. The largest entry
// before normalization is bounded by (1+56)*65536^2. Multiplying
// by a reduced field inverse still fits in signed 64 bits.
int rankgauss(vector<vector<Z>> X){
   int m=X[0].size(),n=X.size(),r=0;
   for(int i=0;i<n&&r<m;i++){
      auto &row=X[i];
      for(int j=0;j<r;j++){
          Z scale=mod(-row[j]);if(!scale)continue;
          for(int k=j+1;k<m;k++)row[k]+=scale*X[j][k];
      }
      int c=r;while(c<m&&!mod(row[c]))c++;
      if(c==m)continue;
      if(c!=r)for(auto& b:X)swap(b[r],b[c]);
      Z a=inv[mod(row[r])];
      for(int k=r;k<m;k++)row[k]=mod(a*row[k]);
      if(r!=i)swap(X[i],X[r]);
      r++;
   }
   return r;
}
int rk(const vector<int>&f,const Mat&A){
   vector<vector<Z>> X(A.size());
   for(int i=0;i<(int)A.size();i++){X[i].reserve(A[i].size());for(int z:A[i])X[i].push_back(f[z]);}
   return rankgauss(move(X));
}
void init(){
  for(int a=2;a*a<=p;a++)assert(p%a);
  for(int d=2;d*d<=p;d++)assert(p%d);
  inv[1]=1;
  for(int i=2;i<p;i++)inv[i]=mod(-(p/i)*inv[p%i]);
}
int main(){
 static_assert(p==65537 || p==65521);
 init();
 for(int r=1;r<=80;r++){
   vector<Case> cs;
   for(int e=7;2*e<r;e++)for(int m=e+1;m<r;m++)if(gcd(e,m)==1){
     int q=e*m-e-m-r;if(q<=m)continue;
     for(int i=1;i*e<r;i++)if((r-i*e)%m==0){
       int j=(r-i*e)/m,k=(i+1)*(j+1);
       if(k>=6)cs.push_back({e,m,q,i,j,k,r});
     }
   }
   if(cs.empty())continue;
   map<int,Mat> matrices;
   for(auto C:cs){
      int n=min(C.e-2,C.k-1);
      assert(n>=5&&n<=11);
      if(matrices.count(n))continue;
      auto cols=upto(n);
      vector<P> rows;
      for(auto tail:upto(min(20,r-n))){
         int t=r-n-weight(tail);
         if(t%2||tail.find(char(2))!=P::npos)continue;
         rows.push_back(P(t/2,char(2))+tail);
      }
      matrices[n]=prepare(rows,cols);
   }
   int fail=0;
   for(auto C:cs){
      auto f=eval(C);
      int n=min(C.e-2,C.k-1);
      auto &A=matrices.at(n);
      int d=rk(f,A);
      if(d!=(int)A[0].size()){fail++;cerr<<"fail "<<C.e<<" "<<C.m<<" "<<C.q<<" "<<C.i<<" "<<C.j<<" "<<n<<" "<<d<<"/"<<A[0].size()<<endl;}
      cout<<C.e<<" "<<C.m<<" "<<C.q<<" "<<C.i<<" "<<C.j<<" "<<r<<" "<<n+1<<" "<<A.size()<<" "<<A[0].size()<<" "<<d<<"\n";
   }
   assert(fail==0);
 }
}
