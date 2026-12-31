// Shared finite input and certificate syntax. All offsets start at zero.
#pragma once
#ifdef NDEBUG
#error "Keep assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using Count=long long;
using Matrix=array<array<unsigned char,10>,10>;
struct Edge {int y,a,b,c;};
struct Model {
    int u,v,n,m,r,s,weight;
    vector<int> H,levels;
    vector<array<int,10>> V;
    vector<vector<Edge>> G;
    int D[10][200][200];
    explicit Model(istream &in){
        in>>u>>v>>n>>m>>r>>s>>weight;
        assert(in && n>0 && n<=400 && s>0 && s<=200 && r>=2 && r<=3 && weight>0);
        H.resize(n); V.resize(n); G.resize(n);
        set<int> heights;
        for(int x=0;x<n;x++){
            in>>H[x]; assert(2<=H[x] && H[x]<=9);
            heights.insert(H[x]);
            for(int k=0;k<=H[x];k++){
                in>>V[x][k];assert(0<=V[x][k] && V[x][k]<s);
            }
        }
        for(int i=0;i<m;i++){
            int x;Edge e;
            in>>x>>e.y>>e.a>>e.b>>e.c;
            assert(in && 0<=x && x<n && 0<=e.y && e.y<n);
            assert(0<=e.a && e.a<e.b && e.b<=H[x] && e.a<e.c && e.c<=H[e.y]);
            assert(H[e.y]==H[x]+e.c-e.b);
            G[x].push_back(e); assert(G[x].size()<256);
        }
        levels.assign(heights.begin(),heights.end());
        assert(int(levels.size())==r);
        for(int h:levels){
            int k;in>>k;assert(k==h);
            for(int i=0;i<s;i++) for(int j=0;j<s;j++) in>>D[h][i][j];
        }
        assert(in);
    }
};
// A block for each starting path. Word zero is a count. Each following
// word gives a surviving flag, a 23-bit parent and an 8-bit edge index.
constexpr uint32_t surviving=1u<<31;
inline void put32(ostream &out,uint32_t x){
    for(int j=0;j<4;j++)out.put(char((x>>(8*j))&255));
    assert(out);
}
inline uint32_t get32(istream &in){
    uint32_t x=0;
    for(int j=0;j<4;j++){
        int c=in.get(); assert(c>=0); x|=uint32_t(c)<<(8*j);
    }
    return x;
}
