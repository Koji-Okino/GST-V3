// Two positions only. Count their exchanges, allowing all legal substitutions
// for free. An optional minimum length for position 0 excludes short visits.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <deque>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
struct Edit {int target, begin, end, new_end;};
struct Factor {
    int n;
    vector<int> len;
    vector<vector<Edit>> edits;
    void read(){
        cin>>n; len.resize(n); edits.resize(n);
        for (auto &a:len){cin>>a; assert(1<=a && a<=7);}
        int m; cin>>m;
        while(m--){
            int i,j,a,b,c; cin>>i>>j>>a>>b>>c;
            assert(0<=a && a<b && a<c && b<=len[i] && c<=len[j]);
            assert(len[i]-b==len[j]-c);
            edits[i].push_back({j,a,b,c});
        }
    }
};
int main(){
    int jobs; cin>>jobs;
    while(jobs--){
        Factor f[2]; for(auto &t:f)t.read();
        int minimum; cin>>minimum;
        const int width=*max_element(f[0].len.begin(),f[0].len.end())
                       +*max_element(f[1].len.begin(),f[1].len.end());
        const int stride=1<<width, n=f[1].n;
        // A low bit is an early step. A one denotes the second position.
        auto read_id=[&](){
            int p,q,u; cin>>p>>q>>u;
            assert(f[0].len[p]>=minimum && __builtin_popcount(u)==f[1].len[q]);
            assert(u>=0 && u<(1<<(f[0].len[p]+f[1].len[q])));
            return (p*n+q)*stride+u;
        };
        const int source=read_id(),target=read_id();
        assert(int64_t(f[0].n)*n*stride<100000000);
        vector<int16_t> d(f[0].n*n*stride,32767);
        deque<pair<int,int>> live;
        d[source]=0; live.emplace_front(source,0);
        while(!live.empty()){
            auto [x,k]=live.front(); live.pop_front();
            if(k!=d[x])continue;
            if(x==target)break;
            const int paths[2]={(x/stride)/n,(x/stride)%n};
            int word=x%stride, len=f[0].len[paths[0]]+f[1].len[paths[1]];
            int at[2][7],used[2]={0,0};
            for(int j=0;j<len;j++){
                int side=(word>>j)&1;
                at[side][used[side]++]=j;
                if(j && ((word>>(j-1))&1)!=side){
                    int y=x^(3<<(j-1));
                    if(d[y]>k+1){d[y]=k+1; live.emplace_back(y,k+1);}
                }
            }
            for(int t=0;t<2;t++)for(auto e:f[t].edits[paths[t]]){
                if(t==0 && f[0].len[e.target]<minimum)continue;
                int a=at[t][e.begin], b=at[t][e.end-1]+1;
                if(b-a!=e.end-e.begin)continue;
                int c=a+e.new_end-e.begin;
                int v=(word&((1<<a)-1)) | ((word>>b)<<c);
                if(t)v|=(1<<c)-(1<<a);
                int y=((t?paths[0]:e.target)*n+(t?e.target:paths[1]))*stride+v;
                if(d[y]>k){d[y]=k; live.emplace_front(y,k);}
            }
        }
        assert(d[target]<32767);
        cout<<d[target]<<"\n";
    }
    assert(cin);
}
