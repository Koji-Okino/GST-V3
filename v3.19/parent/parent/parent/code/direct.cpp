// Directly mark six failed cells, or count exceptional prefixes by block sizes.
// For repairs, compress child subsets by incidence including future test cells.
#include <gmpxx.h>
#include <sys/resource.h>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>
using namespace std;
using M=unsigned long long;
using Poly=map<int,mpz_class>;
int card(M x){return __builtin_popcountll(x);}
M lower(M x){return x&-x;}
int index1(M x){return __builtin_ctzll(x);}
struct Calculation{
    bool restore;
    M extra[6]={}, edges[7][45]={};
    vector<pair<M,int>> bounds[7];
    unordered_map<M,Poly> memo[7];
    vector<M> twin[7];
    void prepare(){
        if(!restore)return;
        for(int d=2;d<=6;d++){
            map<vector<int>,M> by;
            for(int k=0;k<45;k++){
                M x=1ULL<<k;
                if(k==8||k==16)continue;
                vector<int> sig;
                for(auto [m,c]:bounds[d])sig.push_back(bool(m&x));
                if(d==2)for(int j=1;j<6;j+=2)sig.push_back(bool(extra[j]&x));
                by[sig]|=x;
            }
            for(auto &[s,m]:by)if(card(m)>1)twin[d].push_back(m);
        }
    }
    int tag(M s,int d){
        if(!restore||d>2)return 0;
        int f=0;
        for(int i=d-1;i<6;i+=2)if(card(extra[i]&s)>1)f|=1<<i;
        return f;
    }
    void read(){
        int n;cin>>n;
        M used=0;
        for(int i=0;i<n;i++){
            M m;cin>>m;
            int b=1;
            while((1<<b)<card(m))b++;
            for(int k=1;k<=b;k++)bounds[k].push_back({m,1<<(b-k)});
            for(M v=m;v;v-=lower(v))edges[b][index1(v)]|=m^lower(v);
            if(card(m)!=45)used|=m;
        }
        if(restore){
            for(auto &m:extra){cin>>m;used|=m;}
            assert(used==(((1ULL<<45)-1)^(1ULL<<8)^(1ULL<<16)));
        }
    }
    Poly solve(int d,M s){
        if(!s)return {{0,1}};
        if(d==7){
            assert(card(s)<=3);
            // marks 1 and 32 encode one pair or one triple, no carry below 32
            return {{card(s)==2?1:(card(s)==3?32:0),1}};
        }
        if(card(s)==1)return {{0,1<<(7-d)}};
        for(M m:twin[d]){
            int n=card(m&s);s&=~m;
            while(n--){s|=lower(m);m^=lower(m);}
        }
        auto &mem=memo[d];
        if(auto it=mem.find(s);it!=mem.end())return it->second;
        vector<pair<M,M>> pieces;
        for(M rest=s;rest;){
            M a=lower(rest),b=0,fr=a;
            bool even=true;
            while(fr){
                M p=lower(fr);fr^=p;
                M adj=edges[d][index1(p)]&s;
                even=(a&p)!=0;
                if(adj&(even?a:b)){mem[s]={};return {};}
                fr|=adj&~(a|b);
                (even?b:a)|=adj;
            }
            pieces.push_back({a,b});
            rest&=~(a|b);
        }
        vector<pair<M,int>> tests;
        for(auto [m,c]:bounds[d])if(card(m&s)>c && c>1)tests.emplace_back(m&s,c);
        auto score=[&](auto t){
            int z=50*card(t.first|t.second);
            for(auto [m,k]:tests)z+=card((t.first|t.second)&m);
            return z;
        };
        stable_sort(pieces.begin(),pieces.end(),[&](auto a,auto b){return score(a)>score(b);});
        // Check each remaining cardinality condition at the last touching component.
        vector<vector<pair<M,int>>> at(pieces.size());
        for(auto [m,c]:tests){
            int j=int(pieces.size())-1;
            while(!((pieces[j].first|pieces[j].second)&m))j--;
            at[j].push_back({m,c});
        }
        Poly z;
        auto walk=[&](auto&& self,int j,M a,M b)->void{
            for(auto [m,c]:at[j-1])if(card(a&m)>c||card(b&m)>c)return;
            if(j==int(pieces.size())){
                auto left=solve(d+1,a);
                if(left.empty())return;
                auto right=solve(d+1,b);
                int h=tag(a,d)|tag(b,d);
                for(auto &[u,x]:left)for(auto &[v,y]:right)
                    z[restore?(h|u|v):(u+v)]+=x*y;
                return;
            }
            auto [x,y]=pieces[j];
            self(self,j+1,a|x,b|y);
            self(self,j+1,a|y,b|x);
        };
        walk(walk,1,pieces[0].first,pieces[0].second);
        for(auto &[u,x]:z)x*=2;
        mem.emplace(s,z);
        return z;
    }
    void run(){
        M all=(1ULL<<45)-1;
        if(restore)all^=(1ULL<<8)|(1ULL<<16);
        auto result=solve(1,all);
        for(auto &[u,x]:result){
            if(restore)x*=21*20;
            cout<<(restore?"repair":"exception")<<" "<<u<<" "<<x<<endl;
        }
    }
};
int main(){
    rlimit lim{27500000000ULL,27500000000ULL};
    if(setrlimit(RLIMIT_AS,&lim))return 1;
    for(int i=0;i<2;i++){
        Calculation task;
        task.restore=i==1;task.read();task.prepare();task.run();
    }
}
