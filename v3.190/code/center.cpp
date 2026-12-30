// Additional finite check over the field of order 65537.
// Example: g++ -O3 -std=c++17 -fopenmp center.cpp -o center
// See centered190.py for generating the template, then running both modes.
// The main verifier checks correspondence with the input file from [1].
// This file uses its assignment and recomputes the specified ranks.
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
constexpr Z p=65537;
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
// Derivation. In [2, (6)] take v_i=u_i-T and use
// E_h(v_i)=v_i(v_i-x)^h, i.e. sum_{t=0}^h binom(h,t)(-x)^(h-t) Delta_t.
// Apply (6) there to each product of the binomial factor with F.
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
  assert(2<=w && w<=106);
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
   // w<=106, N<10000, s<=292. The sum of absolute recurrence
   // coefficients is < 2300000. Even multiplying by the inverse
   // before reducing costs less than 2300000 * 65536^2.
   Z N=C.e*C.m,s=C.e+C.m;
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
// Use all centered factors, even at indices above 9. Including every
// weight through the cutoff gives the same row span as (7), since
// M_j = sum_l binom(j,l) x^(j-l) y_l and the change is unitriangular.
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
// before normalization is bounded by (177+336)*65536^2. Multiplying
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
void columns(const vector<Case>& z, int h){
   Mat A[10][2];
   for(int e=6;e<=9;e++)for(int j=0;j<2;j++)A[e][j]=prepare(upto(h),parts(j+23,e));

   int failed=0;
   #pragma omp parallel for schedule(dynamic) reduction(+:failed)
   for(int i=0;i<(int)z.size();i++){
      auto C=z[i];auto F=eval(C);auto& a=A[min(C.e,9)];
      int d=rk(F,a[0]),t=rk(F,a[1]);
      if(d!=C.a||t!=C.b||d!=(int)a[0][0].size()||t!=(int)a[1][0].size()){failed++;cerr<<"fail "<<C.e<<" "<<C.m<<" "<<C.q<<" rank "<<d<<" "<<t<<" expected "<<C.a<<" "<<C.b<<endl;}
   }
   assert(!failed);
   cout<<"H"<<h<<" "<<z.size()<<" full column rank"<<endl;
}
void init(){
  for(int a=2;a*a<=p;a++)assert(p%a);
  for(int d=2;d*d<=p;d++)assert(p%d);
  inv[1]=1;
  for(int i=2;i<p;i++)inv[i]=mod(-(p/i)*inv[p%i]);
}
struct Term{int y,a,q,c;};
struct Det{Mat ids; vector<Term> terms; int width;};
void scalar(const vector<Case>& z,const char* path){
  ifstream in(path);assert(in);
  map<array<int,4>,int> alpha;
  vector<Det> ds(7);
  int num=0;
  for(auto &D:ds){
    vector<P> cols;
    map<P,int> y;
    array<int,4> a;
    while(in>>a[0]&&a[0]>=0){
      int q,c;in>>a[1]>>a[2]>>a[3]>>q;
      P t;
      for(int h=2;h<=9;h++){
        int j;in>>j;assert(in&&j>=0&&j<=12);
        t+=P(j,char(h));
      }
      in>>c;
      assert(in&&q>=0&&q<50&&c>=0&&c<p);
      assert(weight(t)==(&D==ds.data()?23:24));
      auto [it,added]=y.emplace(t,y.size());
      if(added)cols.push_back(t);
      int k=alpha.emplace(a,alpha.size()).first->second;
      D.terms.push_back({it->second,k,q,c});
      num++;
    }
    assert(in&&a[0]==-1);
    D.ids=prepare(upto(14),cols);
    D.width=cols.size();
    assert(D.width>0 && D.width<=177);
    assert(D.width==(&D==ds.data()?120:177));
  }
  assert(alpha.count({0,0,0,0})&&alpha.size()==336&&num==1028970);
  int failed=0;
  #pragma omp parallel for schedule(dynamic) reduction(+:failed)
  for(int i=0;i<(int)z.size();i++){
    auto C=z[i];auto F=eval(C);
    Z qs[50]={1};for(int h=1;h<50;h++)qs[h]=mod(qs[h-1]*C.q);
    vector<vector<Z>> X;
    for(auto &D:ds){
       vector<array<Z,336>> base(D.width);
       for(auto t:D.terms)base[t.y][t.a]+=t.c*qs[t.q];
       for(auto& row:base)for(Z& v:row)v=mod(v);
       for(auto& ids:D.ids){
          vector<Z> a(336);
          for(int k=0;k<D.width;k++){
             Z v=F[ids[k]];auto& b=base[k];
             for(int j=0;j<336;j++)a[j]+=v*b[j];
          }
          X.push_back(move(a));
       }
    }
    int r=rankgauss(move(X));
    if(r!=336){failed++;cerr<<"fail "<<C.e<<" "<<C.m<<" "<<C.q<<" rank "<<r<<endl;}
  }
  assert(!failed);
  cout<<"S14 "<<z.size()<<" rank 336"<<endl;
}

// D in the centered column basis (1, y_2, y_3, y_4, y_2^2)
// with powers of x suppressed. The minus sign in T=-x has no effect on rank.
void direct_cases(const vector<Case>& cases) {
    // Reserving once avoids a large transient allocation at r = 106.
    ops.reserve(64000000);
    steps.reserve(3511700);
    idx.reserve(3511700);
    map<int,vector<Case>> groups;
    for (auto t:cases) groups[t.r].push_back(t);
    int passed = 0;
    for(const auto& group:groups) {
        int r=group.first;
        assert(24<=r && r<=106);
        vector<P> tails = r%2 ? vector<P>{{3},{5},{3,4},{7},{3,3,3},{4,5}}
                              : vector<P>{{},{4},{3,3},{6},{4,4},{3,5}};
        for (auto &row: tails) {
            row += P((r-4-weight(row))/2,char(2));
            assert(weight(row)==r-4);
        }
        auto A=prepare(tails,vector<P>{{},{2},{3},{4},{2,2}});
        for(auto C:group.second){
            int rank = rk(eval(C),A);
            if(rank!=5) cerr<<C.e<<" "<<C.m<<" "<<C.q<<" rank "<<rank<<endl;
            assert(rank==5 && C.d==5);
            ++passed;
        }
        assert(steps.size()<=3511700 && ops.size()<=64000000);
    }
    assert(passed==346);
    cout<<"D "<<passed<<" rank 5"<<endl;
}

int main(int argc,char **argv){
  assert(argc==2);
  init();
  map<string,vector<Case>> db;
  string hd;
  getline(cin,hd);
  Case C;
  while(cin>>C.e>>C.m>>C.q>>C.i>>C.j>>C.k>>C.r>>C.test>>C.a>>C.b>>C.c>>C.d){
    assert(6<=C.e&&C.e<=38&&C.e<C.m&&C.m<=254&&C.m<C.q&&C.q<=5081);
    assert(C.r==C.e*C.m-C.e-C.m-C.q&&C.r<=921);
    assert(C.test=="D" ? (C.r>=24&&C.r<=106) : C.r>60);
    if(C.test=="S14")assert(C.c==336);
    db[C.test].push_back(C);
  }
  assert(cin.eof()&&db.size()==4);
  assert(db["D"].size()==346&&db["H17"].size()==14487);
  assert(db["H20"].size()==2444&&db["S14"].size()==597);
  if(string(argv[1])=="D") { direct_cases(db.at("D")); return 0; }
  columns(db.at("H17"),17);
  columns(db.at("H20"),20);
  scalar(db.at("S14"),argv[1]);
}
