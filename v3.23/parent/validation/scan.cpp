// All switch assignments. Bit i of row j records reachability within the current radius.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
#include <cassert>
using namespace std;
using Row = array<uint64_t,7>;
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
    assert(n>1 && n<=448 && k>0);
    Graph edges=read_edges();
    vector<Choices> menu(k);
    int total=1;
    for(auto &switches:menu){
        int m; cin>>m; total*=m;
        for(int j=0;j<m;j++) switches.push_back(read_edges());
    }
    vector<Row> unit(n),g(n),h(n); vector<int> len(n);for(auto &x:len)cin>>x;
    assert(cin);
    for(int v=0;v<n;v++) unit[v][v/64]|=1ULL<<(v%64);
    Row all{};
    for(int v=0;v<n;v++) all[v/64]|=1ULL<<(v%64);
    assert(n==388 && total==16384);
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
        int D[10][10]={};
        Row masks[10]={};
        for(int j=0;j<n;j++)masks[len[j]][j/64]|=1ULL<<(j%64);
        while(true){
            h=g;
            for(auto [a,b]:edges)
                for(int j=0;j<7;j++){
                    h[a][j]|=g[b][j]; h[b][j]|=g[a][j];
                }
            r++;
            assert(r<n);
            for(int a=0;a<n;a++)for(int j=0;j<7;j++){
                auto add=g[a][j]^h[a][j];
                if (add) for(int k=len[a];k<=9;k++) if(add&masks[k][j]) D[len[a]][k]=r;
            }
            if(all_of(h.begin(),h.end(),[&](const Row &row){return row==all;})) break;
            g.swap(h);
        }
        cout<<id<<" "<<r;for(int i=7;i<=9;i++)for(int j=i;j<=9;j++) cout<<" "<<D[i][j]; cout<<"\n";
    }
}
