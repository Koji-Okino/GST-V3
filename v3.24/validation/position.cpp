// One assignment per graph. A bit denotes a source path, never a choice of rule.
// Synchronous expansion on the undirected graph computes the three eccentricities.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using U=uint64_t;
using Edge=pair<int,int>;
using Graph=vector<Edge>;
Graph read_graph(int n){
    int k;cin>>k;Graph g(k);
    for(auto &[i,j]:g){cin>>i>>j;assert(0<=i&&i<j&&j<n);}
    return g;
}
int main(){
    int runs;cin>>runs;
    while(runs--){
        int n,r;cin>>n>>r;
        vector<int> lg(n);
        for(int &x:lg)cin>>x;
        auto cut=read_graph(n);
        Graph g=read_graph(n);
        vector<vector<Graph>> opt(r);
        int N=1;
        for(auto &menu:opt){
            int k;cin>>k;N*=k;
            for(int i=0;i<k;i++)menu.push_back(read_graph(n));
        }
        const int groups=(n+63)/64;
        vector<vector<U>> interesting(groups,vector<U>(n));
        for(auto [i,j]:cut){
            interesting[i/64][j]|=U(1)<<(i%64);
            interesting[j/64][i]|=U(1)<<(j%64);
        }
        map<pair<int,int>,int> hist;
        vector<U> now(n),after(n);
        int fixed=g.size();
        for(int z=0;z<N;z++){
            int a=z;
            g.resize(fixed);
            for(auto &menu:opt){
                auto &choice=menu[a%menu.size()];a/=menu.size();
                g.insert(g.end(),choice.begin(),choice.end());
            }
            int d=0,e=0,c=0;
            for(int q=0;q<groups;q++){
                fill(now.begin(),now.end(),0);
                U full=0,longs=0;
                for(int i=q*64;i<min(n,64*q+64);i++){
                    now[i]=U(1)<<(i%64);full|=now[i];if(lg[i])longs|=now[i];
                }
                int t=0;
                for(;;){
                    after=now;
                    for(auto [i,j]:g){after[i]|=now[j];after[j]|=now[i];}
                    ++t;
                    bool done=true;
                    for(int i=0;i<n;i++){
                        U delta=after[i]^now[i];
                        if(lg[i]&&(longs&delta))e=max(t,e);
                        if(interesting[q][i]&delta)c=max(t,c);
                        done &= after[i]==full;
                    }
                    now.swap(after);
                    if(done)break;
                    assert(t<n);
                }
                d=max(t,d);
            }
            assert(c==e && d>=e && d-e<=1);
            hist[{d,e}]++;
        }
        cout<<N<<" "<<hist.size();
        for(auto [de,cnt]:hist)cout<<" "<<de.first<<" "<<de.second<<" "<<cnt;
        cout<<endl;
    }
    assert(cin);
}
