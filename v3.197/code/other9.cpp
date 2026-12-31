// Alternative h=9 test adapted from v3.196 other8.cpp. Use beta=0, A=e,
// (24), (27), (26) and a second prime. The rows are fixed.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
#ifdef GST_COMPARE_9
#include "rank9.cpp"
#ifdef GST_SECOND
constexpr int P=998244353;
#else
constexpr int P=1000000007;
#endif
#else
constexpr int P=998244353;
#endif
using namespace std;
using Z=int64_t;
using Key=string;
constexpr int W=6630;
int mod(Z a){ a%=P;return a<0?a+P:a; }
int inv[W+2],fact[W+2],rec[W+2];
int wt(const Key& a){return accumulate(a.begin(),a.end(),0);}
#ifdef GST_TEN
constexpr int L=27, ncols=30, nrows=48, nweight=9, maxpart=18;
#else
constexpr int L=23, ncols=22, nrows=26, nweight=8, maxpart=15;
#endif
using Table=array<int,L+1>;
Table base(int A,int B,int r){
    vector<Z> old(A+2),f(A+2);
    vector<Z> powers;
    Table out{};
    constexpr int b=0; // Eq. (24), beta=0.
    for(int a=0;2*a<=r;++a){
        const int d=r-2*a;
        f[0]=a?mod(Z(A-b)*(d+1)*(d+2)*old[0]-2*Z(inv[A])*old[2]):1;
        for(int l=1;l<=min(A,d);l++){
            Z x=Z(A+1-l)*(r-B*(l-1))*f[l-1];
            if(a)x-=2*a*(Z(A-b*l)*(d+2-l)*old[l]-(l+1)*old[l+1]);
            f[l]=mod(Z(mod(x))*inv[l]);
        }
        f.swap(old);
        Z g=mod(old[0]*fact[d]%P*rec[r]);
        powers.push_back(mod(g*rec[a]));
        if(d>L)continue;
        // Convolution with exp(-t) converts shifted powers to centered powers.
        Z sum=0;
        for(int j=0;j<=a;j++)
            sum+=((a-j)%2?-1:1)*powers[j]*rec[a-j]%P;
        out[d]=mod(Z(mod(sum))*fact[a]);
    }
    return out;
}
// A state represents G(y_2^((r-z)/2) times product indexed by t).
// Edges are affine in 1, N, s and r. z is at most L in this run.
struct Edge {int index; Z c,N,s,r;};
struct State {int z; bool division;vector<Edge> terms;};
struct Graph {
    vector<State> list;
    map<pair<int,Key>,int> memo;
    int push(State a){
        int id=list.size();
        for(auto e:a.terms)assert(0<=e.index && e.index<id);
        list.push_back(move(a));return id;
    }
    int get(int z, Key t){
        sort(t.begin(),t.end());
        assert(0<=z && z<=L && wt(t)<=z);
        auto key=make_pair(z,t);
        auto it=memo.find(key); if(it!=memo.end())return it->second;
        if(t.empty())return memo[key]=push({z,false,{}});
        int d=z-wt(t),h=t.back()-2; t.pop_back();assert(h>0);
        State node{z,true,{}};
        auto add=[&](Key u,int zz,int v,int w,Z c,Z N=0,Z s=0,Z r=0){
            int two=0;
            for(int val:{v,w}){
                if(val==1)return;
                if(val==2)two++;
                if(val>=3)u+=char(val);
            }
            int id=get(zz-2*two,u);
            node.terms.push_back({id,c,N,s,r});
        };
        add(t,z-2,h,0,h-d,-1,-h,1);
        add(t,z-2,h-1,0,h,0,-h);
        for(int l=0;l<=h;l++)add(t,z-2,l,h-l,0,1);
        for(int l=0;l<h;l++)add(t,z-2,l,h-l-1,0,1);
        if(d)add(t,z-2,h+1,0,-d);
        for(int l=0;l<int(t.size());l++){
            Key y=t;int b=y[l];y.erase(l,1);
            add(y,z-2,b+h,0,-b);
            add(y,z-2,b+h-1,0,-b);
            add(y,z-2,b-1,h+1,b);
            add(y,z-2,b-1,h,b);
        }
        add(t,z,h+1,0,z-2,0,0,-1);
        return memo[key]=push(move(node));
    }
    vector<int> outputs;
    void entry(int z,Key t){
        outputs.push_back(get(z,t));
    }
    vector<int> run(int e,int m,int r){
        Table y=base(e,m,r);
        vector<int> values;values.reserve(list.size());
        for(const State& a:list){
            assert(a.z<=r);
            if(a.terms.empty()){values.push_back(y[a.z]);continue;}
            Z sum=0;
            for(const Edge &b:a.terms)sum+=(b.c+b.N*(e*m)+b.s*(e+m)+b.r*r)*values[b.index];
            int w=mod(sum);
            values.push_back(a.division?mod(Z(w)*inv[r-a.z+2]):w);
        }
        vector<int> out;
        for(int id:outputs)out.push_back(values[id]);
        return out;
    }
};
vector<Key> parts(int w,int mx){
  if(!w)return {""};
  vector<Key> out;
  for(int l=2;l<=min(w,mx);l++)for(auto t:parts(w-l,l))out.push_back(t+char(l));
  return out;
}
vector<Key> upto(int w){
  vector<Key> out;
  for(int l=0;l<=w;l++)for(auto t:parts(l,l))out.push_back(t);
  return out;
}
int det(vector<int> a){
    // Eliminate the last column first, swapping rows if necessary.
    Z result=1;
    constexpr int n=ncols;
    assert(a.size()==n*n);
    for(int k=n-1;k>=0;--k){
        int i=k;
        while(i>=0 && !a[i*n+k])--i;
        if(i<0)return 0;
        if(i!=k){
            for(int j=0;j<=k;++j)swap(a[i*n+j],a[k*n+j]);
            result=P-result;
        }
        Z pivot=a[k*n+k];
        result=result*pivot%P;
        // Extended Euclidean algorithm.
        Z x=0,y=1,u=P,v=pivot;
        while(v){
            Z q=u/v;
            x-=q*y;swap(x,y);u-=q*v;swap(u,v);
        }
        assert(u==1 && mod(x*pivot)==1);
        for(int l=0;l<k;l++){
            Z c=mod(x*a[l*n+k]);
            for(int j=0;j<k;j++)a[l*n+j]=mod(a[l*n+j]-c*a[k*n+j]);
        }
    }
    return int(result);
}
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    constexpr int n=nweight;
    inv[1]=fact[0]=rec[0]=1;
    for(int l=1;l<=W+1;l++){
        if(l>1)inv[l]=mod(-Z(P/l)*inv[P%l]);
        fact[l]=mod(Z(l)*fact[l-1]);rec[l]=mod(Z(inv[l])*rec[l-1]);
    }
    auto cols=upto(n);
    assert(cols.size()==ncols);
    Graph g[2];
    for(int parity:{0,1}){
        int rows=0;
        for(auto t:upto(maxpart)){
            int z=n+wt(t);
            if(z%2!=parity || t.find(char(2))!=Key::npos)continue;
            for(auto c:cols){
                int d=z; Key u=t;
                for(int h:c)if(h==2)d-=2;else u+=char(h);
                g[parity].entry(d,u);
            }
            if(++rows==nrows)break;
        }
        assert(rows==nrows);
    }
#ifdef GST_COMPARE_9
    Plan plans[2]={{n,0,nrows},{n,1,nrows}};
    Verify<P> left;
    vector<int> all;
#endif
    int e,m,q,i,j,r,k; Z mask;
    while(cin>>e>>m>>q>>i>>j>>r>>k){
#ifdef GST_TEN
        auto first=left.select(plans[r%2],e,m,r,&all);
        mask=first.first;
        assert(e>=11 && e<=23 && m<=30 && r>=56 && r<=153 && k==10);
#else
        if(!(cin>>mask))return 2;
#endif
        assert(e>=n+2 && e<=81 && e<m && m<=129 && gcd(e,m)==1 && q>m && r<=6630 && r>=42);
        assert(r==e*m-e-m-q && r==i*e+j*m && k==(i+1)*(j+1));
        auto table=g[r%2].run(e,m,r);
        assert(mask>0 && mask<(Z(1)<<nrows));
        vector<int> submatrix;
        for(int t=0;t<nrows;++t)
            if(mask&(Z(1)<<t))
                submatrix.insert(submatrix.end(),table.begin()+ncols*t,table.begin()+ncols*(t+1));
        int residue=det(submatrix);
        assert(residue);
#ifdef GST_COMPARE_9
#ifndef GST_TEN
        auto first=left.select(plans[r%2],e,m,r,&all);
#else
        cout<<mask<<'\t';
#endif
        assert(all.size()==nrows*ncols && table==all);
        assert(first.first==mask && first.second==residue);
#endif
        cout<<residue<<'\n';
    }
    assert(cin.eof());
}
