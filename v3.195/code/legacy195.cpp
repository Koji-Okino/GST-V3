// GST v3.195, adapted from v3.194 center194.cpp for h=3,...,7 and r<=60.
// No elementary-series recurrence (24) is used. The Python wrapper selects
// and evaluates the recorded minors from the matrices emitted here.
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
  assert(2<=w && w<=60);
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
void batch(const vector<Case>& jobs,const Mat& A){
  constexpr int W=32;
  using Lane=array<int,W>;
  if(jobs.empty())return;
  vector<Lane> f(steps.size());
  f[0].fill(1);
  for(int offset=0;offset<(int)jobs.size();offset+=W){
    Lane N={},s={}; int r=jobs[offset].r;
    int size=min(W,(int)jobs.size()-offset);
    for(int l=0;l<size;l++){
       auto c=jobs[l+offset]; N[l]=c.e*c.m;s[l]=c.e+c.m;
       assert(N[l]<10000 && s[l]<200 && c.r==r);
    }
    for(int id=1;id<int(steps.size());id++){
       auto [w,h,u,v,begin,end]=steps[id];
       assert(w<=r);
       Lane split={},join={};
       for(int j=begin;j<end;j++){
          auto &op=ops[j];
          const Lane& a=f[op.id];
          if(op.b){
             for(int l=0;l<W;l++)split[l]+=op.b*a[l];
          }else{
             for(int l=0;l<W;l++)join[l]+=op.a*a[l];
          }
       }
       for(int l=0;l<W;l++){
          Z a=Z(N[l])*split[l]+join[l];
          if(u>=0)a+=Z(N[l]+w-h-1-h*(s[l]-2))*f[u][l];
          if(v>=0)a-=Z(h)*(s[l]-1)*f[v][l];
          f[id][l]=mod(a*inv[r-w+1]);
       }
    }
    for(int l=0;l<size;l++){
       auto c=jobs[offset+l];
       cout<<c.e<<' '<<c.m<<' '<<c.q<<' '<<c.i<<' '<<c.j<<' '<<r<<' '<<c.k;
       for (const auto &row:A)for(int col:row)cout<<' '<<f[col][l];
       cout<<'\n';
    }
  }
  cout.flush();
}

int main(){
    static_assert(p==65537);
    inv[1]=1;
    for(int i=2;i<p;i++)inv[i]=mod(-(p/i)*inv[p%i]);
    int n,r,s;
    int last=0;
    while(cin>>n>>r>>s){
        assert(n>=2 && n<=6 && last<=r && r<=60 && s>0 && s<=1401);
        last=r;
        vector<P> rows;
        const size_t count=n==2?3:n==3?4:n==4?9:13;
        for(auto tail:upto(15)){
            int t=r-n-weight(tail);
            if(t<0 || t%2 || tail.find(char(2))!=P::npos)continue;
            rows.push_back(P(t/2,char(2))+tail);
            if(rows.size()==count)break;
        }
        assert(rows.size()==count);
        Mat A=prepare(rows,upto(n));
        vector<Case> jobs(s);
        for(auto& c:jobs){
            cin>>c.e>>c.m>>c.q>>c.i>>c.j>>c.r>>c.k;
            assert(cin && c.r==r && c.e>=n+2 && c.m>c.e && c.m<c.q);
            assert(c.r==c.e*c.m-c.e-c.m-c.q && c.r==c.i*c.e+c.j*c.m);
        }
        batch(jobs,A);
    }
    assert(cin.eof());
}
