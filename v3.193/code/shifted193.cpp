// Independent computation of the mixed matrices via [5, (3)-(6)], adapted from v3.191.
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
constexpr int p=65519;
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
int choose[98][98],reciprocal[98];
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
    assert(h>=1 && w<=97);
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
vector<int> evaluate(int e,int m,int r,int length){
    vector<int> v(length); v[0]=1;
    Wide N=e*m;
    assert(N<3200 && e+m<=120);
    for(int i=1;i<length;i++){
        const auto &a=rules[i];
        Wide t=0;
        if(a.weight){
            assert(a.weight<=r);
            t=(N+r-a.h*(e+m))*v[a.linear];
            for(int j=a.start;j<a.start+a.length;j++){
                auto z=edges[j];
                t+=v[z.target]*(z.coefficient>0?N:z.coefficient);
            }
            v[i]=mod(Wide(mod(t))*reciprocal[r-a.weight+1]);
        }else{
            for(int j=a.start;j<a.start+a.length;j++){
                auto z=edges[j];
                t+=Wide(v[z.target])*z.coefficient;
            }
            v[i]=mod(t);
        }
    }
    return v;
}
using Matrix=vector<vector<int>>;
int rank_of(Matrix a,const vector<int>& v){
    for(auto& row:a)for(int& x:row)x=v[x];
    int rank=0;
    for(int j=0;j<int(a[0].size());j++){
        int i=rank;
        while(i<int(a.size()) && !a[i][j])i++;
        if(i==int(a.size()))continue;
        swap(a[i],a[rank]);
        int s=inverse(a[rank][j]);
        for(int l=rank+1;l<int(a.size());l++){
            Wide c=mod(Wide(s)*a[l][j]);
            for(int k=j;k<int(a[0].size());k++)
                a[l][k]=mod(a[l][k]-c*a[rank][k]);
        }
        rank++;
    }
    return rank;
}
vector<Key> partitions(int bound,int minpart){
    vector<Key> v={""};
    for(int j=minpart;j<=bound;j++)
        for(size_t i=0;i<v.size();i++)
            if(weight(v[i])+j<=bound)v.push_back(v[i]+char(j));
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
    for(int n=0;n<=97;n++){
        if(n)reciprocal[n]=inverse(n);
        choose[n][0]=choose[n][n]=1;
        for(int k=1;k<n;k++)choose[n][k]=(choose[n-1][k-1]+choose[n-1][k])%p;
    }
    vector<array<int,10>> jobs;
    for(array<int,10> x;cin>>x[0]>>x[1]>>x[2]>>x[3]>>x[4]>>x[5]>>x[6]>>x[7]>>x[8]>>x[9];)
        jobs.push_back(x);
    int cases=0;
    for(int r=1;r<=97;r++){
        array<Matrix,12> tests;
        for(auto [e,m,q,i,j,w,h,rows,cols,expected]:jobs)if(w==r){
            assert(w==e*m-e-m-q && r==e*i+m*j && h==6 && (i+1)*(j+1)>=8);
            assert(h>=6 && h<=12);
            auto& a=tests[h-1];
            if(a.empty())a=matrix(r,h-1);
            assert(int(a.size())==rows && int(a[0].size())==cols);
            auto v=evaluate(e,m,r,int(rules.size()));
            int k=rank_of(a,v);
            assert(k==cols && k==expected);
            cases++;
        }
    }
    assert(cases==554 && jobs.size()==554);
    cout<<"Shifted recurrence modulo "<<p<<", full column rank in "<<cases<<" matrices.\n";
}
