// Breadth-first search on complete two-position histories. Symbols A and B
// name positions, not steps. An edge is a swap or a contiguous substitution.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
struct Move {int j,a,b,c;};
struct Factor {
    int n;
    vector<int> length;
    vector<vector<Move>> edits;
    void read(){
        cin>>n; length.resize(n); edits.resize(n);
        for(auto &x:length)cin>>x;
        int m;cin>>m;
        while(m--){
            int i,j,a,b,c;cin>>i>>j>>a>>b>>c;
            assert(length[i]-b==length[j]-c && a<b && a<c);
            edits[i].push_back({j,a,b,c});
        }
    }
};
struct Hist{int p,q; unsigned bits;};
uint64_t key(int i,int j,unsigned b){return ((uint64_t(i)*65536+j)<<32)|b;}
int main(){
    int runs;cin>>runs;
    while(runs--){
        Factor A,B;A.read();B.read();
        vector<Hist> state;
        unordered_map<uint64_t,int> id;
        for(int p=0;p<A.n;p++)for(int q=0;q<B.n;q++){
            int a=A.length[p],b=B.length[q];
            assert(a+b<28);
            for(unsigned u=0;u<(1u<<(a+b));u++)if(__builtin_popcount(u)==b){
                int k=state.size();state.push_back({p,q,u});id.emplace(key(p,q,u),k);
            }
        }
        int n=state.size(); assert(n==int(id.size()));
        vector<vector<int>> graph(n);
        auto ones=[](int k){return (1u<<k)-1;};
        for(int k=0;k<n;k++){
            auto [p,q,u]=state[k]; int a=A.length[p],b=B.length[q];
            int ord[2][32]={},at[2]={};
            for(int j=0;j<a+b;j++){
                int bit=(u>>j)&1;
                ord[bit][at[bit]++]=j;
                if(j+1<a+b && int((u>>(j+1))&1)!=bit)
                    graph[k].push_back(id.at(key(p,q,u^(3u<<j))));
            }
            for(int bit=0;bit<2;bit++)for(auto m:bit?B.edits[q]:A.edits[p]){
                int l=ord[bit][m.a],r=ord[bit][m.b-1]+1;
                if(r-l!=m.b-m.a)continue;
                int len=m.c-m.a;
                unsigned next=(u&ones(l))|((bit?ones(len):0)<<l)|((u>>r)<<(l+len));
                graph[k].push_back(id.at(key(bit?p:m.j,bit?m.j:q,next)));
            }
        }
        for(int k=0;k<n;k++)for(int x:graph[k])
            assert(find(graph[x].begin(),graph[x].end(),k)!=graph[x].end());
        vector<int> d(n),queue(n);
        auto bfs=[&](int k){
            fill(d.begin(),d.end(),-1);queue[0]=k;d[k]=0;int tail=1;
            for(int j=0;j<tail;j++)for(int x:graph[queue[j]])if(d[x]<0){
                d[x]=d[queue[j]]+1;queue[tail++]=x;
            }
            assert(tail==n);
        };
        int mode;cin>>mode;
        cout<<n<<" ";
        if(mode==0){
            vector<vector<int>> high(A.n,vector<int>(A.n,0));
            for(int k=0;k<n;k++){
                bfs(k);
                for(int j=0;j<n;j++){
                    auto &v=high[state[k].p][state[j].p];v=max(v,d[j]);
                }
            }
            for(int i=0;i<A.n;i++)for(int j=i;j<A.n;j++)cout<<high[i][j]<<" ";
        }else{
            while(mode--){
                int p,q,r,s; unsigned a,b;cin>>p>>q>>a>>r>>s>>b;
                bfs(id.at(key(p,q,a)));
                cout<<d[id.at(key(r,s,b))]<<" ";
            }
        }
        cout<<"\n";
    }
    assert(cin);
}
