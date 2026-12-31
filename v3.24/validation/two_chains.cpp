// Explicit histories for one focal path and two fixed, distinguishable chains.
// Letters a, b, c are positions. The occurrence number gives the step.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
using State=pair<int,string>;
struct Edit {int next, begin, end, new_end;};

int main(){
    for(int digit=0;digit<2;digit++){
        array<int,10> length;
        for(int &a:length)cin>>a;
        int count;
        cin>>count;
        vector<Edit> edits[10];
        while(count--){
            int i,j,l,r,s;
            cin>>i>>j>>l>>r>>s;
            assert(length[i]-r==length[j]-s && l<r && l<s);
            edits[i].push_back({j,l,r,s});
        }
        for(auto [a,b]:vector<pair<int,int>>{{1,1},{1,2},{1,3},{2,2}}){
            map<State,int> id;
            vector<State> states;
            for(int i=0;i<10;i++){
                string word=string(length[i],'a')+string(a,'b')+string(b,'c');
                do{
                    id[{i,word}]=int(states.size());
                    states.emplace_back(i,word);
                }while(next_permutation(word.begin(),word.end()));
            }
            int n=int(states.size());
            assert(n==int(id.size()));
            vector<vector<int>> g(n);
            for(int u=0;u<n;u++){
                auto [p,s]=states[u];
                for(int i=1;i<int(s.size());i++)if(s[i]!=s[i-1]){
                    swap(s[i],s[i-1]);
                    g[u].push_back(id.at({p,s}));
                    swap(s[i],s[i-1]);
                }
                vector<int> at;
                for(int j=0;j<int(s.size());j++)if(s[j]=='a')at.push_back(j);
                for(auto [q,l,r,k]:edits[p]){
                    int x=at[l],y=at[r-1]+1;
                    if(y-x!=r-l)continue; // a chain step interrupts the rule
                    string result=s.substr(0,x)+string(k-l,'a')+s.substr(y);
                    g[u].push_back(id.at({q,result}));
                }
            }
            for(int u=0;u<n;u++)for(int v:g[u])
                assert(find(g[v].begin(),g[v].end(),u)!=g[v].end());
            vector<int> d(n),queue(n);
            int high[10][10]={};
            for(int k=0;k<n;k++){
                fill(d.begin(),d.end(),-1);
                queue[0]=k; d[k]=0;
                int tail=1;
                for(int f=0;f<tail;f++){
                    int u=queue[f];
                    int &e=high[states[k].first][states[u].first];
                    e=max(e,d[u]);
                    for(int v:g[u])if(d[v]<0){
                        d[v]=d[u]+1;
                        queue[tail++]=v;
                    }
                }
                assert(tail==n);
            }
            cout<<digit<<' '<<a<<' '<<b<<' '<<n;
            for(int i=0;i<10;i++)for(int j=i;j<10;j++){
                assert(high[i][j]==high[j][i]);
                cout<<' '<<high[i][j];
            }
            cout<<"\n";
        }
    }
    assert(cin);
}
