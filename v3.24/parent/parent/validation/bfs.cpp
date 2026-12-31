// A second diameter calculation. Unweighted BFS from each path.
// The caller supplies the edges from the contextual rule builder.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <utility>
using Edge=std::pair<int,int>;
constexpr int n=388;
using List=std::vector<Edge>;
int getint(){ int x; if(std::scanf("%d",&x)!=1) std::abort();return x; }
List readlist(){
    List out;
    int m=getint();
    for(int i=0;i<m;++i){
        int x=getint(),y=getint();
        assert(x>=0 && x<n && y>=0 && y<n);
        out.emplace_back(x,y);
    }
    return out;
}
int main(){
    int len[n];
    for(int &v:len){v=getint();assert(7<=v && v<=9);}
    List common=readlist();
    std::array<std::vector<List>,9> choices;
    int total=1;
    for(auto &c:choices){
        int radix=getint();total*=radix;
        while(radix-->0)c.push_back(readlist());
    }
    assert(total==16384);
    for(int id=0;id<total;++id){
        int deg[n]={},g[n][20];
        auto add=[&](const List &ls){
            for(auto [i,j]:ls){
                assert(deg[i]<20 && deg[j]<20);
                g[i][deg[i]++]=j;g[j][deg[j]++]=i;
            }
        };
        add(common);
        int rem=id;
        for(int i=8;i>=0;--i){
            const auto &c=choices[i];add(c[rem%c.size()]);rem/=c.size();
        }
        int best=0,by[10][10]={};
        for(int s=0;s<n;++s){
            int q[n],d[n];std::fill(d,d+n,-1);
            q[0]=s;d[s]=0;int tail=1;
            for(int k=0;k<tail;++k){
                int u=q[k];
                for(int j=0;j<deg[u];++j){
                    int v=g[u][j];
                    if(d[v]<0){d[v]=d[u]+1;q[tail++]=v;}
                }
            }
            assert(tail==n);
            best=std::max(best,d[q[n-1]]);
            for(int v=0;v<n;++v)by[len[s]][len[v]]=std::max(by[len[s]][len[v]],d[v]);
        }
        std::printf("%d %d",id,best);
        for(int x=7;x<=9;++x)for(int y=x;y<=9;++y)std::printf(" %d",by[x][y]);
        std::puts("");
    }
}
