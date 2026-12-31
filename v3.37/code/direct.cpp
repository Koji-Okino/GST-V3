// GST v3.37. Direct color enumeration and BFS distances on linear extensions.
// The only inputs are the posets and the list of thirteen profiles.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
using N=uint64_t;
using Word=vector<int>;
using Table=map<pair<char,int>,N>;
using Poly=map<pair<int,int>,N>;
using Count=array<int,4>;
const Word active{2,7,12,15,17};
const Word oriented{7,15,17};
struct Poset {
    int id,n,lo; vector<Word> before,adj,parts,words;
    void generate(){
        Word used(n),w;
        function<void()> add=[&](){
            if(int(w.size())==n){words.push_back(w);return;}
            for(int i=0;i<n;i++)if(!used[i]&&all_of(before[i].begin(),before[i].end(),[&](int x){return used[x];})){
                used[i]=1;w.push_back(i);add();w.pop_back();used[i]=0;
            }
        };add();
        fill(used.begin(),used.end(),0);
        for(int i=0;i<n;i++)if(!used[i]){
            Word g={i};used[i]=1;
            for(size_t j=0;j<g.size();j++)for(int a:adj[g[j]])if(!used[a]){used[a]=1;g.push_back(a);}
            sort(g.begin(),g.end());parts.push_back(g);
        }
    }
    Table bfs_counts()const{
        map<Word,int> ids;
        for(size_t i=0;i<words.size();i++)ids[words[i]]=i;
        vector<Word> G(words.size());Word ord(words.size());
        for(size_t i=0;i<words.size();i++){
            Word w=words[i];
            for(int j=1;j<n;j++){
                swap(w[j-1],w[j]);if(ids.count(w))G[i].push_back(ids.at(w));swap(w[j-1],w[j]);
            }
            if(parts.size()==2)for(int k=0;k<2;k++){
                Word g(w.begin(),w.begin()+parts[k].size());sort(g.begin(),g.end());
                if(g==parts[k])ord[i]=k==0?1:-1;
            }
        }
        Table counts;
        for(size_t i=0;i<words.size();i++){
            Word queue={int(i)},dist(words.size(),-1);dist[i]=0;
            for(size_t j=0;j<queue.size();j++){
                int v=queue[j];for(int u:G[v])if(dist[u]<0){dist[u]=dist[v]+1;queue.push_back(u);}
                char s=(ord[i]*ord[v]!=-1)?'0':ord[i]>0?'+':'-';
                counts[{s,dist[v]}]++;
            }
            assert(queue.size()==words.size());
        }
        return counts;
    }
};
int main(int argc,char**argv){
    assert(argc==4);rlimit lim{27500000000ULL,27500000000ULL};
    assert(setrlimit(RLIMIT_AS,&lim)==0);
    ifstream spec(argv[1]),file(argv[2]);assert(spec&&file);
    string out=string(argv[3])+"/";
    ofstream local(out+"local.csv"),signs(out+"signs.csv"),dist(out+"distribution.csv");
    local<<"record,sign,cost,ordered_pairs\n";signs<<"profile,signs,feasible\n";
    dist<<"profile,mask,cost,tuples247,tuples260\n";
    int n;spec>>n;assert(n==12);
    map<int,Table> counts;map<int,N> common;
    map<int,int> first;Word sizes;N pair_count=0;
    for(int i=0;i<n;i++){
        Poset p;int top,m,canonical;
        spec>>p.id>>top>>p.lo>>p.n>>m>>canonical;
        p.before.resize(p.n);p.adj.resize(p.n);
        for(int j=0;j<m;j++){int x,y;spec>>x>>y;p.before[y].push_back(x);p.adj[x].push_back(y);p.adj[y].push_back(x);}
        p.generate();
        if(p.id==3)common[p.lo]=p.words.size();
        if(!canonical){if(p.id!=3)assert(counts.at(p.id)==p.bfs_counts());continue;}
        if(p.id==3){sizes.push_back(p.n);continue;}
        first[p.id]=sizes.size();
        for(const auto&g:p.parts)sizes.push_back(g.size());
        counts[p.id]=p.bfs_counts();
        if(find(active.begin(),active.end(),p.id)!=active.end()){
            for(auto [sd,x]:counts[p.id]){local<<p.id<<','<<sd.first<<','<<sd.second<<','<<x<<'\n';pair_count+=x;}
        }else assert(p.words.size()==1);
    }
    assert(sizes.size()==12 && common[247]==8 && common[260]==2);
    string line;getline(file,line);vector<Count> targets;map<Count,int> index;
    while(getline(file,line)){
        replace(line.begin(),line.end(),',',' ');istringstream ss(line);
        int a,b,c,e,f;ss>>a>>b>>c>>e>>f;assert(ss&&a==c+f&&a+b+e==41);
        Count t={f,c,b,e};index[t]=targets.size();targets.push_back(t);
    }
    assert(index.size()==13);
    vector<set<string>> feasible(13);N hits=0;
    // Examine every four-color word on the twelve effective blocks.
    const string alphabet="+-0";const N total=N(1)<<(2*sizes.size());
    for(N w=0;w<total;w++){
        Count t{};int colors[12];N v=w;
        for(int j=0;j<12;j++){colors[j]=v&3;v>>=2;t[colors[j]]+=sizes[j];}
        auto it=index.find(t);if(it==index.end())continue;
        ++hits;vector<string> cand={""};
        for(int r:oriented){
            int j=first[r];string allow=colors[j]==colors[j+1]?alphabet:colors[j]<colors[j+1]?"+":"-";
            vector<string> next;
            for(auto &x:cand)for(char s:allow)next.push_back(x+s);
            cand.swap(next);
        }
        feasible[it->second].insert(cand.begin(),cand.end());
    }
    // Disjoint exact signatures prevent duplicate path tuples.
    N accepted=0,rows=0;
    for(int i=0;i<13;i++){
        Poly P;
        for(char x:alphabet)for(char y:alphabet)for(char z:alphabet){
            string sig{x,y,z};bool yes=feasible[i].count(sig);
            signs<<i<<','<<sig<<','<<int(yes)<<'\n';if(!yes)continue;
            ++accepted;Poly temp={{{0,0},1}};
            for(int k=0;k<5;k++){
                int r=active[k];Poly Q;
                const auto it=find(oriented.begin(),oriented.end(),r);
                for(auto [a,n0]:temp)for(auto [b,n1]:counts.at(r)){
                    if(it!=oriented.end()&&b.first!=sig[it-oriented.begin()])continue;
                    Q[{a.first|(b.second?(1<<k):0),a.second+b.second}]+=n0*n1;
                }
                temp.swap(Q);
            }
            for(auto [a,n0]:temp)P[a]+=n0;
        }
        for(auto [a,n0]:P){
            dist<<i<<','<<a.first<<','<<a.second<<','<<n0*common[247]<<','<<n0*common[260]<<'\n';rows++;
        }
    }
    cout<<"PASS "<<total<<" block assignments, "<<hits<<" target colorings, "<<pair_count<<" ordered pairs by BFS, "
        <<accepted<<" accepted profile/sign triples, "<<rows<<" distribution rows\n";
}
