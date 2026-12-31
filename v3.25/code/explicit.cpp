// Exhaustive history graphs, with unrestricted intermediate projections.
// The input gives each factor's paths, substitutions and the predictions
// for its two focal walk classes. Only the final comparisons use predictions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
struct Rule {int dest,a,b,c;};
struct Factor {
    int n;
    vector<int> len;
    vector<vector<Rule>> rule;
    void read(){
        cin>>n;len.resize(n);rule.resize(n);
        for(int &x:len)cin>>x;
        int m;cin>>m;
        while(m--){
            int i,j,a,b,c;cin>>i>>j>>a>>b>>c;
            assert(a<b && a<c && len[i]-b==len[j]-c);
            rule[i].push_back({j,a,b,c});
        }
    }
};
struct Expect{int base,mat[8][8];};
struct Mark{
    int p,b,c,n,cut[16],rank[16];
};
Mark mark(const string &s,int m){
    Mark h{};h.p=s[0];h.b=s[1];h.c=s[2];
    int k=0,b=0,c=m;
    for(int i=3;i<int(s.size());i++){
        if(!s[i]){k++;continue;}
        int id=(s[i]==1 ? b++ : c++);
        h.cut[id]=k;h.rank[id]=i;h.n++;
    }
    return h;
}
int main(){
    int runs;cin>>runs;
    for(int run=0;run<runs;run++){
        int mode,z;cin>>mode>>z;
        Factor t[3];for(auto &x:t)x.read();
        Expect expect[10][10][2]{};
        for(int k=0;k<149;k++){
            int i,j,f;cin>>i>>j>>f;
            auto &e=expect[i][j][f];cin>>e.base;
            for(int a=0;a<=t[0].len[i];a++)for(int b=0;b<=t[0].len[j];b++)cin>>e.mat[a][b];
        }
        unordered_map<string,int> index;
        vector<string> st;
        for(int i=0;i<t[0].n;i++)for(int j=0;j<t[1].n;j++)for(int k=0;k<t[2].n;k++){
            string s{char(i),char(j),char(k)};
            for(int a=0;a<3;a++)s+=string(t[a].len[s[a]],char(a));
            do{
                int id=st.size();index.emplace(s,id);st.push_back(s);
            }while(next_permutation(s.begin()+3,s.end()));
        }
        int n=st.size();assert(int(index.size())==n);
        vector<vector<int>> adj(n);vector<int> sh(n);vector<Mark> marks;
        for(int j=0;j<n;j++){
            string s=st[j];sh[j]=t[0].len[s[0]]==6;
            marks.push_back(mark(s,t[1].len[s[1]]));
            int at[3][16],num[3]={};
            for(int i=3;i<int(s.size());i++){
                int a=s[i];at[a][num[a]++]=i;
                if(i>3&&s[i]!=s[i-1]){
                    swap(s[i],s[i-1]);adj[j].push_back(index.at(s));swap(s[i],s[i-1]);
                }
            }
            for(int a=0;a<3;a++)for(auto r:t[a].rule[s[a]]){
                int u=at[a][r.a],v=at[a][r.b-1]+1;
                if(v-u!=r.b-r.a)continue;
                string x=s.substr(0,u)+string(r.c-r.a,char(a))+s.substr(v);
                x[a]=r.dest;adj[j].push_back(index.at(x));
            }
        }
        for(int i=0;i<n;i++)for(int j:adj[i])assert(find(adj[j].begin(),adj[j].end(),i)!=adj[j].end());
        vector<int> d(2*n),q(2*n);
        auto bfs=[&](int i){
            fill(d.begin(),d.end(),-1);q[0]=i+sh[i]*n;d[q[0]]=0;
            int tail=1;
            for(int r=0;r<tail;r++){
                int u=q[r];bool flag=u>=n;
                for(int j:adj[flag?u-n:u]){
                    int v=j+(flag||sh[j]?n:0);
                    if(d[v]<0){d[v]=d[u]+1;q[tail++]=v;}
                }
            }
        };
        uint64_t pairs=0,classes=0;
        struct Top {int best=-1; uint64_t total=0,L=0,tie=0,S=0;};
        Top maxima[10][10];
        auto check=[&](int i,int j){
            auto &u=marks[i];auto &v=marks[j];assert(u.b==v.b&&u.c==v.c&&u.n==v.n);
            int inv=0;
            for(int a=0;a<u.n;a++)for(int b=0;b<a;b++)inv+=(u.rank[a]<u.rank[b])!=(v.rank[a]<v.rank[b]);
            for(int f=0;f<2;f++){
                if(!f&&(sh[i]||sh[j])){assert(d[j]==-1);continue;}
                auto &e=expect[u.p][v.p][f];int val=e.base+inv;
                for(int a=0;a<u.n;a++)val+=e.mat[u.cut[a]][v.cut[a]];
                if(d[j+f*n]!=val){cerr<<run<<" "<<i<<" "<<j<<" "<<f<<" "<<val<<" "<<d[j+f*n]<<endl;abort();}
                classes++;
            }
            // Count endpoints directly from the two BFS distances.
            if(mode==0){
                auto &r=maxima[u.p][v.p];
                int x=d[j],y=d[j+n];assert(y>=0);
                int val=x<0?y:min(x,y);
                if(val>r.best){r=Top{};r.best=val;}
                if(val==r.best){
                    r.total++;
                    if(x<0||x>y)r.S++;
                    else if(x==y)r.tie++;
                    else r.L++;
                }
            }
            pairs++;
        };
        auto atcut=[&](int p,int b,int k){
            string s{char(p),char(b),char(0)};
            s+=string(k,0)+string(t[1].len[b],1)+string(t[0].len[p]-k,0);
            return index.at(s);
        };
        if(mode==0){
            for(int i=0;i<n;i++){
                bfs(i);
                for(int j=0;j<n;j++)if(st[i][1]==st[j][1]&&st[i][2]==st[j][2])check(i,j);
            }
            for(int a=0;a<10;a++)for(int b=0;b<10;b++){
                auto r=maxima[a][b];
                cout<<"max "<<z<<" "<<t[1].len[0]<<" "<<t[2].len[0]<<" "<<t[1].n*t[2].n
                    <<" "<<a<<" "<<b<<" "<<r.best<<" "<<r.total<<" "<<r.L<<" "<<r.tie<<" "<<r.S<<"\n";
            }
            cout<<"all "<<z<<" "<<t[1].len[0]<<" "<<t[2].len[0]<<" "<<n<<" "<<pairs<<" "<<classes<<endl;
        }else if(mode==1){
            int m=t[1].len[0];
            for(int a=0;a<=7;a++){
                int i=atcut(0,0,a);bfs(i);
                for(int b=0;b<=7;b++)check(i,atcut(0,0,b));
                if(a==0||a==1){
                    int j=atcut(0,0,7),k=atcut(0,0,6);
                    cout<<"cut "<<z<<" "<<m<<" "<<n<<" "<<a<<" "<<d[j]<<" "<<d[j+n]<<" "<<d[k]<<" "<<d[k+n]<<endl;
                }
            }
            cout<<"packed "<<z<<" "<<m<<" "<<n<<" "<<pairs<<" "<<classes<<endl;
        }else{
            assert(mode==2&&z==1);
            int i=atcut(0,1,0),j=atcut(0,1,7);bfs(i);
            assert(d[j]==23&&d[j+n]>=23);
            cout<<"nongraded "<<n<<" "<<d[j]<<" "<<d[j+n]<<endl;
        }
    }
    assert(cin);
}
