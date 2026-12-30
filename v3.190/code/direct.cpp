// Check the fifth Laurent coefficient by six complementary centered tests.
// g++ -O3 -std=c++17 direct.cpp -o direct
// Use fifth190.py to select the 346 rows marked D in fifth190.tsv.
// Define SMALLEST to start from the smallest nonsingleton part instead.
// Optional compile-time -DPRIME=1000000009 for a second modulus.
// Input: one header and six integer columns e,m,q,i,j,k.
// Every data row with lo <= r = ie+jm <= hi is tested.
#include <algorithm>
#include <utility>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Compile with assertions enabled
#endif
#ifndef PRIME
#define PRIME 1000000007
#endif
constexpr int p=PRIME;
using Z=int64_t;
using Key=uint64_t;
using Parts=string; // one byte per part; entries in [2,110]
using Row=array<int,5>;
using Sample=array<Row,6>;
struct Case {int e,m,q,i,j,k;};
struct Rule {int w,h,single,begin,mid,end;};
struct Term {int pos,coef;};
vector<Rule> rules;
vector<Term> terms;
unordered_map<Key,int> ids;
int wt(const Parts& a){return accumulate(a.begin(),a.end(),0);}
int power(Z a,int k){
    Z b=1;
    for(;k>0;k/=2,a=a*a%p)if(k%2)b=b*a%p;
    return int(b);
}
// Each part d consumes d-1 bits consisting of d-2 zeroes and a one.
// The trailing bit is one; the cost of a partition is the bit length.
// Going down a recurrence reduces weight and never increases cost.
int indexof(Parts t){
#ifdef SMALLEST
    sort(t.begin(),t.end());
#else
    sort(t.rbegin(),t.rend());
#endif
    Key code=0;int cost=0;
    for(int d:t){
        assert(d>=2);
        cost+=d-1;
        assert(cost<=56);
        code|=Key(1)<<(cost-1);
    }
    auto found=ids.find(code);
    if(found!=ids.end())return found->second;
    int w=wt(t),h=t[0]-1;
    Parts b=t.substr(1);
    auto attach=[&](int a,int c=1){
        Parts z=b;
        if(a>1)z+=char(a);
        if(c>1)z+=char(c);
        return indexof(z);
    };
    int single=attach(h);
    vector<Term> v;
    for(int a=1;a<=h/2;a++)v.push_back({attach(a,h-a),2-(a+a==h)});
    int k=v.size();
    for(int a=0,z;a<int(b.size());a=z){
        for(z=a+1;z<int(b.size())&&b[z]==b[a];z++){}
        Parts t=b;
        t[a]+=h;
        v.push_back({indexof(t),(z-a)*b[a]});
    }
    int begin=terms.size();
    terms.insert(terms.end(),v.begin(),v.end());
    int id=rules.size();
    rules.push_back({w,h,single,begin,begin+k,int(terms.size())});
    ids.emplace(code,id);
    return id;
}
// Once G=F/(r)_weight is used, suppress M1. Then y_n is obtained
// from sum_j binom(n,j)(-1)^(n-j) M_j with M0=M1=1.
map<Parts,Z> centered(const Parts& test){
    map<Parts,Z> A{{Parts(),1}};
    for(int n:test){
        map<Parts,Z> B;
        for(auto &kv:A){
            Z bin=1;
            for(int j=0;j<=n;j++){
                Parts t=kv.first;
                if(j>=2)t+=char(j);
                Z sign=((n-j)%2?-1:1);
                B[t]=(B[t]+sign*bin*kv.second)%p;
                bin=bin*(n-j)/(j+1);
            }
        }
        A=move(B);
    }
    return A;
}
using Inputs=array<array<vector<Term>,5>,6>;
Inputs build(int r){
    vector<Parts> tails=(r%2
         ? vector<Parts>{{3},{5},{3,4},{7},{3,3,3},{4,5}}
         : vector<Parts>{{},{4},{3,3},{6},{4,4},{3,5}});
    vector<Parts> cols={{},{2},{3},{4},{2,2}};
    Inputs X;
    for(int a=0;a<6;a++){
        int len=r-4-wt(tails[a]);
        assert(len>=0&&len%2==0);
        Parts y=Parts(len/2,char(2))+tails[a];
        for(auto &kv:centered(y))if(kv.second)
            for(int b=0;b<5;b++)
                X[a][b].push_back({indexof(kv.first+cols[b]),int(kv.second)});
    }
    return X;
}
int rank5(Sample X){
    int rank=0;
    for(int j=0;j<5;j++){
        int s=rank;
        while(s<6&&!X[s][j])s++;
        if(s==6)continue;
        swap(X[rank],X[s]);
        for(int a=rank+1;a<6;a++)
            for(int b=4;b>=j;b--)
                X[a][b]=(Z(X[a][b])*X[rank][j]-Z(X[a][j])*X[rank][b])%p;
        rank++;
    }
    return rank;
}
int test(int e,int m,int r,const Inputs& X,const vector<Z>& inv){
    Z N=e*m,s=e+m;
    vector<int> g(rules.size());
    g[0]=1;
    for(int j=1;j<int(rules.size());j++){
        Rule d=rules[j];
        assert(d.w<=r);
        Z split=0,join=0;
        for(int a=d.begin;a<d.mid;a++)split+=Z(g[terms[a].pos])*terms[a].coef;
        for(int a=d.mid;a<d.end;a++)join+=Z(g[terms[a].pos])*terms[a].coef;
        Z value=(N+r-d.h*s)*g[d.single]+N*split-join;
        g[j]=int((value%p)*inv[d.w]%p);
    }
    Sample A{};
    for(int a=0;a<6;a++)for(int b=0;b<5;b++){
        for(auto t:X[a][b])A[a][b]=int((A[a][b]+Z(t.coef)*g[t.pos])%p);
    }
    return rank5(A);
}
int main(int argc,char**argv){
    assert(argc==3);
    int lo=stoi(argv[1]),hi=stoi(argv[2]);
    assert(16<=lo&&lo<=hi&&hi<=106&&1000<p&&p<1500000000);
    for(Z i=2;i*i<=p;i++)assert(p%i);
    string header;getline(cin,header);
    map<int,vector<Case>> data;
    Case t;
    while(cin>>t.e>>t.m>>t.q>>t.i>>t.j>>t.k){
        int r=t.e*t.i+t.m*t.j;
        assert(6<=t.e&&t.e<t.m&&t.m<=254&&t.m<t.q&&gcd(t.e,t.m)==1);
        assert(t.i>=1&&t.j>=1&&t.k==(t.i+1)*(t.j+1)&&t.k>=5);
        assert(r+t.q==t.e*t.m-t.e-t.m);
        if(lo<=r&&r<=hi)data[r].push_back(t);
    }
    assert(cin.eof()&&data.size());
    rules.push_back({});ids[0]=0;
    int count=0,failed=0;
    for(auto &kv:data){
        int r=kv.first;
        auto X=build(r);
        vector<Z> inv(r+1);
        for(int w=1;w<=r;w++)inv[w]=power(r-w+1,p-2);
        for(auto c:kv.second){
            count++;
            int rank=test(c.e,c.m,r,X,inv);
            if(rank<5){
                cerr<<"rank "<<rank<<" at "<<c.e<<" "<<c.m<<" "<<c.q<<endl;
                failed++;
            }
        }
        cout<<"r "<<r<<" cases "<<kv.second.size()<<" moments "<<rules.size()<<endl;
    }
    cout<<"Modulus "<<p<<", cases "<<count<<", rank 5 for "<<count-failed<<", exceptions "<<failed<<endl;
    return failed!=0;
}
