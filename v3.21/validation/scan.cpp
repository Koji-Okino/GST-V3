// All switch assignments. Bit i of row j records reachability within the current radius.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
#include <cassert>
using namespace std;
using Row = array<uint64_t,6>;
using Graph = vector<pair<int,int>>;
using Choices = vector<Graph>;
int n;
Graph read_edges() {
    Graph v; int m;
    cin>>m;
    for(int i=0;i<m;i++){int a,b; cin>>a>>b; assert(a>=0 && a<n && b>=0 && b<n && a!=b);v.emplace_back(a,b);}
    return v;
}
int main(){
    int k;
    cin>>n>>k;
    assert(n>1 && n<=384 && k>0);
    Graph edges=read_edges();
    vector<Choices> menu(k);
    int total=1;
    for(auto &switches:menu){
        int m; cin>>m; total*=m;
        for(int j=0;j<m;j++) switches.push_back(read_edges());
    }
    vector<Row> good(n),unit(n),g(n),h(n);
    for(auto [a,b]:read_edges()){
        good[a][b/64]|=1ULL<<(b%64);
        good[b][a/64]|=1ULL<<(a%64);
    }
    assert(cin);
    for(int v=0;v<n;v++) unit[v][v/64]|=1ULL<<(v%64);
    Row all{};
    for(int v=0;v<n;v++) all[v/64]|=1ULL<<(v%64);
    int fixed=edges.size();
    for(int id=0;id<total;id++){
        edges.resize(fixed);
        int x=id;
        for(int i=k-1;i>=0;i--){
            const auto &c=menu[i][x%menu[i].size()]; x/=menu[i].size();
            edges.insert(edges.end(),c.begin(),c.end());
        }
        g=unit;
        int r=0;
        while(true){
            h=g;
            for(auto [a,b]:edges)
                for(int j=0;j<6;j++){
                    h[a][j]|=g[b][j]; h[b][j]|=g[a][j];
                }
            r++;
            assert(r<n);
            if(all_of(h.begin(),h.end(),[&](const Row &row){return row==all;})) break;
            g.swap(h);
        }
        int far=0, certified=0;
        for(int a=0;a<n;a++)for(int j=0;j<6;j++){
            auto diff=all[j]^g[a][j];
            far+=__builtin_popcountll(diff);
            certified+=__builtin_popcountll(diff&good[a][j]);
        }
        assert(far>0 && !(far%2) && !(certified%2));
        cout<<id<<" "<<r<<" "<<far/2<<" "<<certified/2<<"\n";
    }
}
