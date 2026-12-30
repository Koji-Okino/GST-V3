#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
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
// Centered recurrence of v3.191, sweep.cpp. Take v_i=u_i-T and use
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
// Delete the largest part at each step. Insert the new parts in
// ascending order, so only the initial moment keys need sorting.
int moment(P t);
int insert_parts(P t, int y, int z=0){
  if(y==1 || z==1)return -1;
  if(y)t.insert(upper_bound(t.begin(),t.end(),char(y)),char(y));
  if(z)t.insert(upper_bound(t.begin(),t.end(),char(z)),char(z));
  return moment(move(t));
}
int moment(P t){
  auto got=idx.find(t);if(got!=idx.end())return got->second;
  int w=weight(t), h=t.back()-1;t.pop_back();
  assert(2<=w && w<=97);
  vector<Op> terms;
  terms.reserve(h+4*t.size());
  auto add=[&](int a,int b,const P& rest, int y=0,int z=0){
      if(y==1||z==1)return;
      terms.push_back({insert_parts(rest,y,z),a,b});
  };
  int u=insert_parts(t,h),v=insert_parts(t,h-1);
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
  t+=char(h+1);
  assert(idx.emplace(move(t),pos).second);
  return pos;
}
struct Case {int e,m,q,i,j,r,k;};
vector<int> eval(Case C){
   // w<=97, N<=575, s<=50. The sum of absolute recurrence
   // coefficients is < 130000. Even multiplying by the inverse
   // before reducing costs less than 130000 * 65536^2.
   Z N=C.e*C.m,s=C.e+C.m; assert(N<=575 && s<=50);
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
// complementary weight r-n. No row padding is allowed.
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
      for(auto c:cols){
          c+=r;
          sort(c.begin(),c.end());
          line.push_back(moment(move(c)));
      }
      A.push_back(line);
   }
   return A;
}
// Incremental elimination, recording a nonsingular minor. The
// Python wrapper recomputes its determinant over the integers.
void certificate(const vector<int>& f,const Mat& A){
    array<array<int,7>,7> basis{};
    vector<int> rows,cols;
    int det=1;
    for(int i=0;i<(int)A.size() && rows.size()<7;i++){
        assert(A[i].size()==7);
        array<int,7> v{};
        for(int j=0;j<7;j++)v[j]=f[A[i][j]];
        for(int c:cols){
            Z scale=v[c];
            for(int j=c;j<7;j++)v[j]=mod(v[j]-scale*basis[c][j]);
        }
        int pivot=0;
        while(pivot<7 && !v[pivot])pivot++;
        if(pivot==7)continue;
        for(int c:cols)if(c>pivot)det=-det;
        det=mod(Z(det)*v[pivot]);
        Z scale=inv[v[pivot]];
        for(int j=pivot;j<7;j++)basis[pivot][j]=mod(scale*v[j]);
        rows.push_back(i);
        cols.push_back(pivot);
    }
    assert(rows.size()==7 && det!=0);
    cout<<' '<<A.size()<<' '<<det;
    for(int i:rows)cout<<' '<<i+1;
    for(int i:rows)for(int u:A[i])cout<<' '<<f[u];
    cout<<'\n';
}

int main(){
    static_assert(p==65537 || p==65521);
    for(int d=2;d*d<=p;d++)assert(p%d);
    inv[1]=1;
    for(int i=2;i<p;i++)inv[i]=mod(-(p/i)*inv[p%i]);
    steps.reserve(550000);
    ops.reserve(14000000);
    idx.reserve(560000);
    Case c;
    int old=-1;
    Mat A;
    while(cin>>c.e>>c.m>>c.q>>c.i>>c.j>>c.r>>c.k){
        int r=c.r;
        if(r!=old){
            assert(r>old && r>=81 && r<=97);
            vector<P> rows;
            for(auto tail:upto(11)){
                int t=r-5-weight(tail);
                if(t%2 || tail.find(char(2))!=P::npos)continue;
                rows.push_back(P(t/2,char(2))+tail);
            }
            A=prepare(rows,upto(5));
            old=r;
        }
        assert(c.m>c.e && c.e>=7 && gcd(c.e,c.m)==1 && c.q>c.m);
        assert(c.i>0 && c.j>0 && r==c.i*c.e+c.j*c.m);
        assert(c.k==(c.i+1)*(c.j+1) && r==c.e*c.m-c.e-c.m-c.q);
        cout<<c.e<<' '<<c.m<<' '<<c.q<<' '<<c.i<<' '<<c.j<<' '<<r<<' '<<c.k;
        certificate(eval(c),A);
    }
    assert(cin.eof());
    cout<<steps.size()<<' '<<ops.size()<<'\n';
}
