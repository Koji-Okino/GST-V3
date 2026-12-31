// GST v3.199. Shifted recurrence, alternative tail and reverse elimination from v3.197 other9.cpp.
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
#include "center.hpp"
#if defined(BOTH) || defined(COMPARE)
#ifndef BOTH
#define BOTH
#endif
namespace centered {
#include "eleven.cpp"
}
constexpr int P=2147483647;
#else
constexpr int P=2147483629;
#endif
using namespace std;
using Z=int64_t;
using Key=string;
constexpr int W=14986;
int mod(Z a){ a%=P;return a<0?a+P:a; }
int inv[W+2],fact[W+2],rec[W+2];
int wt(const Key& a){return accumulate(a.begin(),a.end(),0);}
constexpr int L=32,ncols=42,nweight=10,maxpart=22;
using Table=array<int,L+1>;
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
    vector<int> run(int e,int m,int r,const Table &y){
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
using U=uint64_t;
using T=uint32_t;

constexpr int K=16;
using Tab=Verify<P>::Table;
struct Case {int e,m,q,i,j,r,k;int64_t mask=0;int det=0;};
static inline T red(U x){
    constexpr U mask=2147483647, delta=mask+1-P;
    U t=(x&mask)+delta*(x>>31);
    t=(t&mask)+delta*(t>>31);
    return T(t>=P?t-P:t);
}
T fat[limit+1],invfat[limit+1],iv[limit+1];
// Groups have common e. Unused slots with b>d never feed a needed slot.
void powers(Case *v[],int count,Tab out[]){
    alignas(64) T f[2][123][K]{}, pos[122][K]{}, neg[122][K]{};
    alignas(64) T r[K],d[K];
    const int e=v[0]->e;
    T raw[K][W/2+1];
    for(int j=0;j<K;j++){
        auto c=v[min(j,count-1)];
        assert(c->e==e);
        r[j]=c->r;
        for(int b=1;b<=e;b++){
            int h=(e+1-b)*(c->r-c->m*(b-1));
            pos[b][j]=max(0,h);neg[b][j]=max(0,-h);
        }
    }
    for(int a=0;2*a<=int(r[count-1]);a++){
        auto &prev=f[1-a%2],&curr=f[a%2];
        for(int j=0;j<K;j++){
            d[j]=max(0,int(r[j])-2*a);
            U z=U(e)*(d[j]+1)*(d[j]+2);
            curr[0][j]=a?red(U(2)*P*P+U(red(z))*prev[0][j]-U(2)*iv[e]*prev[2][j]):1;
        }
        for(int b=1;b<=min(e,int(d[count-1]));b++){
            for(int j=0;j<K;j++){
                const U coeff=U(2*a)*e*T(max(0,int(d[j])+2-b));
                U val=U(7100000000ULL)*P+U(pos[b][j])*curr[b-1][j]
                       +U(2*a*(b+1))*prev[b+1][j]-U(neg[b][j])*curr[b-1][j]
                       -U(coeff)*prev[b][j];
                curr[b][j]=red(U(red(val))*iv[b]);
            }
        }
        for(int j=0;j<count;j++) if(2*a<=int(r[j]))
            raw[j][a]=red(U(red(U(curr[0][j])*fat[d[j]]))*invfat[a]);
    }
    for(int j=0;j<count;j++){
        for(int b=r[j]%2;b<=L;b+=2){
            int a=(r[j]-b)/2;
            Z sum=0;
            for(int h=0;h<=a;h++){
                Z term=red(U(raw[j][a-h])*invfat[h]);
                sum+=h%2?-term:term;
            }
            out[j][b]=mod(Z(mod(sum))*fat[a]%P*invfat[r[j]]);
        }
    }
}
#ifdef COMPARE
Table scalar(int A,int B,int r,int b){
    vector<Z> old(A+2),f(A+2);
    vector<Z> powers;
    Table out{};

    for(int a=0;2*a<=r;++a){
        const int d=r-2*a;
        f[0]=a?mod(Z(mod(Z(A-b)*(d+1)*(d+2)))*old[0]-2*Z(inv[A])*old[2]):1;
        for(int l=1;l<=min(A,d);l++){
            Z x=Z(A+1-l)*(r-B*(l-1))*f[l-1];
            if(a)x-=2*a*Z(mod(Z(A-b*l)*(d+2-l)*old[l]-(l+1)*old[l+1]));
            f[l]=mod(Z(mod(x))*inv[l]);
        }
        f.swap(old);
        Z g=mod(old[0]*fact[d]%P*rec[r]);
        powers.push_back(mod(g*rec[a]));
        if(d>L)continue;
        if(b){out[d]=int(g);continue;}
        // Convolution with exp(-t) converts shifted powers to centered powers.
        Z sum=0;
        for(int j=0;j<=a;j++)
            sum+=((a-j)%2?-1:1)*powers[j]*rec[a-j]%P;
        out[d]=mod(Z(mod(sum))*fact[a]);
    }
    return out;
}
#endif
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
    Plan p[2]={{10,0,nrows},{10,1,nrows}};
    Verify<P> engine;
    fat[0]=invfat[0]=1;
    for(int a=1;a<=limit;a++){
        iv[a]=engine.inv[a];fat[a]=red(U(fat[a-1])*a);
        invfat[a]=red(U(invfat[a-1])*iv[a]);
    }
#ifdef BOTH
    for(int j=0;j<=limit;j++){
        centered::iv[j]=iv[j]; centered::fat[j]=fat[j]; centered::invfat[j]=invfat[j];
    }
#endif
    int e,m,q,i,j,r,k; vector<Case> cases;
    int64_t selected;
    while(cin>>e>>m>>q>>i>>j>>r>>k>>selected){
        assert(12<=e&&e<=121&&e<m&&m<=191&&gcd(e,m)==1);
        assert(m<q&&r==e*m-e-m-q&&r>=62&&r<=limit&&r==i*e+j*m);
        assert(i>=0&&j>=0&&k==(i+1)*(j+1)&&k>=11);
        cases.push_back({e,m,q,i,j,r,k,selected});
    }
    assert(cin.eof());
    vector<Case*> order;
    for(auto &c:cases)order.push_back(&c);
    sort(order.begin(),order.end(),[](auto a,auto b){
        return a->e==b->e?a->r<b->r:a->e<b->e;
    });
    for(size_t l=0;l<order.size();){
        size_t end=l+1;
        while(end<order.size()&&end-l<K&&order[end]->e==order[l]->e)end++;
        Tab vals[K]{};
        powers(&order[l],int(end-l),vals);
#ifdef BOTH
        centered::Case batch[K],*ptr[K];
        Tab direct[K]{};
        for(size_t t=l;t<end;t++){
            auto &c=*order[t];
            batch[t-l]={c.e,c.m,c.q,c.i,c.j,c.r,c.k};
            ptr[t-l]=batch+(t-l);
        }
        centered::powers(ptr,int(end-l),direct);
#endif
        for(size_t z=l;z<end;z++){
            auto &c=*order[z];
            assert(c.mask>0 && c.mask<(Z(1)<<nrows));
            auto all=g[c.r%2].run(c.e,c.m,c.r,vals[z-l]);
            vector<int> minor;
            for(int j=0;j<nrows;j++)if(c.mask>>j&1)
                minor.insert(minor.end(),all.begin()+ncols*j,all.begin()+ncols*(j+1));
            c.det=det(minor);
#ifdef COMPARE
            assert(direct[z-l]==scalar(c.e,c.m,c.r,1));
            assert(vals[z-l]==scalar(c.e,c.m,c.r,0));
#endif
#ifdef BOTH
            const auto &b=direct[z-l];
            assert(vals[z-l]==b);
            vector<int> test;
            auto a=engine.select(p[c.r%2],c.e,c.m,c.r,b,&test);
            assert(test==all&&a.first==c.mask&&a.second==c.det);
#endif
        }
        l=end;
    }
    for(auto &c:cases)cout<<c.det<<'\n';
}
