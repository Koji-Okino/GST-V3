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
struct Arc{Edge e; int price;};
using Graph=vector<vector<Arc>>;
struct Family{
    struct Tag{int row,digit,cost;};
    vector<vector<Tag>> tags;
    vector<int> type;
    const Model &g;
    Family(const Model& g,istream& f):tags(g.n),type(g.n),g(g){
        for(int x=0;x<g.n;x++)for(size_t i=0;i<g.G[x].size();i++){
            Tag t; f>>t.row>>t.digit>>t.cost;
            assert(f && t.cost>=0);
            tags[x].push_back(t);
        }
        for(auto &x:type){f>>x;assert(f && 0<=x && x<=2);}
    }
    Graph restrict_to(int row=-2,int digit=-1)const{
        // -2 leaves every row free. -3 fixes all digits at zero.
        Graph G(g.n);
        for(int x=0;x<g.n;x++)for(size_t i=0;i<g.G[x].size();i++){
            Tag t=tags[x][i];
            bool fixed=t.row==-1 || row==-3 || row==t.row;
            if(t.row!=-1 && fixed && t.digit!=(row==-3?0:digit))continue;
            G[x].push_back({g.G[x][i],fixed?1:1+t.cost});
        }
        return G;
    }
    bool special()const{
        return g.u==571 && (g.v==530||g.v==497||g.v==489||g.v==479||g.v==443);
    }
    bool extreme(int p,int q,int h)const{
        return type[p]==1 && type[q]==2 && h==g.levels.back()-1;
    }
};
using CaseList=vector<pair<int,int>>;
static CaseList cases(const Model&g,int p){
    CaseList C;
    for(int q=p;q<g.n;q++)for(int h:g.levels)
        if(h<=min(g.H[p],g.H[q]))C.emplace_back(q,h);
    return C;
}
static const pair<int,int> fix_one[]={{626,0},{626,2},{626,3},{756,0},{756,1},{756,3}};
