// Adapted from GST v3.193, shifted193.cpp, with r up to 118.
// Independent computation of the mixed matrices via GST v3.190, (3)-(6), adapted from v3.191.
// A key is a sorted list of indices >= 2. Powers of x=M_1 are implicit.
// The shifted recurrence is used before any centered products are read.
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
using Wide = int64_t;
using Key = string;
#ifndef PRIME
#define PRIME 65537
#endif
constexpr int p=PRIME;
int mod(Wide x){int z=int(x%p); return z<0?z+p:z;}
int inverse(int a){
    assert(a>0 && a<p);
    Wide v=1;
    for(int b=p-2;b;b/=2){
        if(b%2) v=v*a%p;
        a=int(Wide(a)*a%p);
    }
    assert(v);
    return int(v);
}
int weight(const Key& t){return accumulate(t.begin(),t.end(),0);}
int choose[119][119],reciprocal[119];
struct Edge{int target,coefficient;};
struct Rule{int start,length,weight,h,linear;};
vector<Rule> rules(1);
vector<Edge> edges;
unordered_map<Key,int> dictionary{{"",0}};
// A positive weight marks a shifted-moment recursion. A negative
// coefficient is a join, a positive one multiplies N in the split sum.
int shifted(Key a){
    sort(a.begin(),a.end());
    auto it=dictionary.find(a);
    if(it!=dictionary.end())return it->second;
    int w=weight(a),h=a.back()-1;
    assert(h>=1 && w<=118);
    Key b=a.substr(0,a.size()-1);
    int linear=shifted(h==1?b:b+char(h));
    vector<Edge> terms;
    for(int j=1;j<h;j++){
        Key c=b;
        if(j>1)c+=char(j);
        if(h-j>1)c+=char(h-j);
        terms.push_back({shifted(c),1});
    }
    for(size_t j=0;j<b.size();){
        size_t k=j+1;
        while(k<b.size() && b[k]==b[j])k++;
        Key c=b;
        c[j]=char(b[j]+h);
        terms.push_back({shifted(c),-int(k-j)*b[j]});
        j=k;
    }
    int pos=int(rules.size());
    rules.push_back({int(edges.size()),int(terms.size()),w,h,linear});
    edges.insert(edges.end(),terms.begin(),terms.end());
    dictionary.emplace(a,pos);
    return pos;
}
// This part just changes coordinates by the binomial theorem.
// Keep two separate sorted strings. Combine the copies of y_2 at once.
int convert(const Key& y,Key m){
    if(y.empty())return shifted(m);
    sort(m.begin(),m.end());
    Key key=y+char(0)+m;
    auto it=dictionary.find(key);
    if(it!=dictionary.end())return it->second;
    vector<Edge> terms;
    int j=y.back();
    if(j==2){
        int a=int(y.size());
        for(int l=0;l<=a;l++)
            terms.push_back({shifted(m+Key(l,char(2))),((a-l)%2?-1:1)*choose[a][l]});
    }else{
        Key rest=y.substr(0,y.size()-1);
        for(int k=0;k<=j;k++){
            if(k==1)continue;
            int c=k?choose[j][k]:1-j;
            terms.push_back({convert(rest,k?m+char(k):m),((j-k)%2?-1:1)*c});
        }
    }
    int pos=int(rules.size());
    rules.push_back({int(edges.size()),int(terms.size()),0,0,0});
    edges.insert(edges.end(),terms.begin(),terms.end());
    dictionary.emplace(key,pos);
    return pos;
}

using Val=array<int,56>;
struct Case{int e,m,q,i,j,r,k;};
vector<Val> evaluate(const vector<Case>& tests,int r){
    assert(tests.size()<=56);
    vector<Val> v(rules.size()); v[0].fill(1);
    Val N={},s={};
    for(size_t j=0;j<tests.size();j++){
        auto c=tests[j]; N[j]=c.e*c.m; s[j]=c.e+c.m;
        assert(N[j]<=870 && s[j]<=59 && r==c.r);
    }
    for(size_t idx=1;idx<rules.size();idx++){
        const auto &a=rules[idx];
        if(a.weight){
            assert(a.weight<=r);
            Val splits={},joins={};
            for(int j=a.start;j<a.start+a.length;j++){
                auto z=edges[j];
                const auto& x=v[z.target];
                if(z.coefficient>0){
                    for(int k=0;k<56;k++)splits[k]+=x[k];
                }else{
                    for(int k=0;k<56;k++)joins[k]+=x[k]*z.coefficient;
                }
            }
            for(int k=0;k<56;k++){
                Wide h=Wide(N[k]+r-a.h*s[k])*v[a.linear][k]+Wide(N[k])*splits[k]+joins[k];
                v[idx][k]=mod(h*reciprocal[r-a.weight+1]);
            }
        }else{
            array<Wide,56> value={};
            for(int j=a.start;j<a.start+a.length;j++){
                auto z=edges[j];
                for(int k=0;k<56;k++)value[k]+=Wide(v[z.target][k])*z.coefficient;
            }
            for(int k=0;k<56;k++)v[idx][k]=mod(value[k]);
        }
    }
    return v;
}
using Matrix=vector<vector<int>>;
int determinant(Matrix a){
    int det=1;
    for(int c=0;c<7;c++){
        int i=c;
        while(i<7 && !a[i][c])i++;
        if(i==7)return 0;
        if(i!=c){swap(a[i],a[c]);det=-det;}
        det=mod(Wide(det)*a[c][c]);
        int s=inverse(a[c][c]);
        for(int l=c+1;l<7;l++){
            Wide t=mod(Wide(s)*a[l][c]);
            for(int k=c;k<7;k++)a[l][k]=mod(a[l][k]-t*a[c][k]);
        }
    }
    return det;
}
vector<Key> partitions(int bound,int minpart){
    vector<Key> v={""};
    for(int j=minpart;j<=bound;j++)
        for(size_t i=0;i<v.size();i++)
            if(weight(v[i])+j<=bound)v.push_back(v[i]+char(j));
    sort(v.begin(),v.end(),[](const Key&a,const Key&b){
        if(weight(a)!=weight(b))return weight(a)<weight(b);
        return lexicographical_compare(a.rbegin(),a.rend(),b.rbegin(),b.rend());
    });
    return v;
}
Matrix matrix(int r,int n){
    Matrix rows;
    const auto columns=partitions(n,2);
    for(auto a:partitions(11,3)){
        int d=r-n-weight(a);
        if(d<0 || d%2)continue;
        a=Key(d/2,char(2))+a;
        vector<int> row;
        for(auto b:columns){
            Key c=a+b;
            sort(c.begin(),c.end());
            row.push_back(convert(c,""));
        }
        rows.push_back(move(row));
    }
    return rows;
}
int main(){
    for(int d=2;d*d<=p;d++)assert(p%d!=0);
    for(int n=0;n<=118;n++){
        if(n)reciprocal[n]=inverse(n);
        choose[n][0]=choose[n][n]=1;
        for(int k=1;k<n;k++)choose[n][k]=(choose[n-1][k-1]+choose[n-1][k])%p;
    }

    vector<vector<Case>> all(119);
    Case c;
    while(cin>>c.e>>c.m>>c.q>>c.i>>c.j>>c.r>>c.k){
        assert(c.r>=98 && c.r<=118 && c.r==c.e*c.i+c.m*c.j && c.q==c.e*c.m-c.e-c.m-c.r);
        all[c.r].push_back(c);
    }
    assert(cin.eof());
    rules.reserve(3100000);edges.reserve(108000000);dictionary.reserve(3100000);
    int count=0;
    for(int r=98;r<=118;r++){
        const auto& tests=all[r];
        if(tests.empty())continue;
        auto A=matrix(r,5);
        assert(A.size()==(r%2?12:14) && A[0].size()==7);
        auto v=evaluate(tests,r);
        for(size_t u=0;u<tests.size();u++){
            auto a=tests[u];
            cout<<a.e<<' '<<a.m<<' '<<a.q<<' '<<r;
            bool ok=false;
            for(int z=6;z<int(A.size());z++){
                Matrix m(A.begin(),A.begin()+6);
                m.push_back(A[z]);
                for(auto& row:m)for(auto& elem:row)elem=v[elem][u];
                int d=determinant(m);
                if(d){
                    cout<<' '<<z+1<<' '<<d;
                    for(const auto& row:m)for(int elem:row)cout<<' '<<elem;
                    cout<<'\n';
                    ok=true;
                    break;
                }
            }
            assert(ok);
            count++;
        }
        cout.flush();
    }
    cout<<count<<' '<<rules.size()<<' '<<edges.size()<<'\n';
}
