// v3.23. For one assignment at a time, construct both the path graph
// and the graph with a single cut. Every assertion is part of the test.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions are required
#endif
using namespace std;
const int N=388,M=3780,INF=100000;
struct Edge {int x,y;};
struct List {int n=0,a[48]; void add(int x){assert(n<48);a[n++]=x;}};
struct Part {vector<Edge> paths,marked;};
List fixedPath[N],fixedCut[M],g[N],f[M];
int len[N],off[N+1],radix[9],distM[M],distN[N],queueN[N];
int lo[M],hi[M];
vector<int> bucket[50];
vector<Part> opts[9];
long long searches=0, localCalls=0;
int id(int p,int k){assert(0<=p && p<N && k>=0 && k<=len[p]);return off[p]+k;}
Part readPart(){
    int count;cin>>count;Part p;
    while(count--){
        int i,j,a,b,c;cin>>i>>j>>a>>b>>c;
        assert(a>=0 && b>a && c>a && len[i]-b==len[j]-c && len[i]>=b);
        p.paths.push_back({i,j});
        for(int k=0;k<=a;++k)p.marked.push_back({id(i,k),id(j,k)});
        for(int k=b;k<=len[i];++k)p.marked.push_back({id(i,k),id(j,k+c-b)});
    }
    return p;
}
void insert(const Part &p,List* local,List* cut){
    for(Edge e:p.paths){local[e.x].add(e.y);local[e.y].add(e.x);}
    for(Edge e:p.marked){cut[e.x].add(e.y);cut[e.y].add(e.x);}
}
void localBFS(int x){
    ++localCalls;
    fill(distN,distN+N,-1);distN[x]=0;int last=1;queueN[0]=x;
    for(int i=0;i<last;i++){
        int a=queueN[i];
        for(int k=0;k<g[a].n;++k){
            int b=g[a].a[k];
            if(distN[b]<0){distN[b]=distN[a]+1;queueN[last++]=b;}
        }
    }
    assert(last==N);
}
// Distances up to 44 suffice. Bucket indices have room for the final relaxation.
int cost(int m,int x,int y){
    ++searches;
    fill(distM,distM+M,INF);
    for(auto &b:bucket)b.clear();
    distM[x]=0;bucket[0].push_back(x);
    for(int t=0;t<=44 && t<distM[y];++t){
        for(int a:bucket[t])if(distM[a]==t){
            for(int k=0;k<f[a].n;k++){
                int b=f[a].a[k];
                if(distM[b]>t+1){distM[b]=t+1;bucket[t+1].push_back(b);}
            }
            for(int b=lo[a];b<=hi[a];b+=2)
                if(distM[b]>t+m){distM[b]=t+m;bucket[t+m].push_back(b);}
        }
    }
    assert(distM[y]<=44);return distM[y];
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    for(int i=0;i<N;++i){
        cin>>len[i];off[i+1]=off[i]+len[i]+1;
        for(int k=0;k<=len[i];k++){
            int u=id(i,k);lo[u]=k?u-1:u+1;hi[u]=k==len[i]?u-1:u+1;
        }
    }
    assert(off[N]==M);
    insert(readPart(),fixedPath,fixedCut);
    for(int r=0;r<9;r++){
        cin>>radix[r];for(int j=0;j<radix[r];j++)opts[r].push_back(readPart());
    }
    int n;cin>>n;vector<pair<int,int>> except(n);
    for(auto& p:except)cin>>p.first>>p.second;
    assert(n==17);
    map<pair<int,int>,int> freq;
    int witnesses[4]={},balanced=0,mixed=0;
    for(int t=0;t<16384;t++){
        string code;int d;cin>>code>>d;assert(code.size()==9);
        for(int i=0;i<N;++i){g[i].n=fixedPath[i].n;copy_n(fixedPath[i].a,g[i].n,g[i].a);}
        for(int i=0;i<M;++i){f[i].n=fixedCut[i].n;copy_n(fixedCut[i].a,f[i].n,f[i].a);}
        for(int k=0;k<9;k++){
            int j=code[k]-'0';assert(j>=0 && j<radix[k]);insert(opts[k][j],g,f);
        }
        int value[4]={};
        for(int m=1;m<=3;m++){
            int p,k,q,l,v;cin>>p>>k>>q>>l>>v;
            if(v){
                ++witnesses[m];assert(v==cost(m,id(p,k),id(q,l)));
            }else assert(m>1 && p==-1 && q==-1 && k==-1 && l==-1);
            value[m]=v;
        }
        // At m=1 a shorter path or an unbalanced pair of cuts saves a move.
        // A forced distance at most cap-9 also suffices. Test the remaining cuts.
        int cap=value[1];assert(cap>=25 && cap<=27 && d+9<=cap+1);
        if(cap<9+d){
            for(auto [p,q]:except){
                localBFS(p);
                if(distN[q]+9>cap){
                    for(int k=0;k<=9;k++){
                        assert(cost(1,id(p,k),id(q,9-k))<=cap);++balanced;
                    }
                }
            }
        }
        // For strict m=2 count all 8-by-9 pairs at distance 18.
        // Python supplied the pairs covered by applicable plans. Coverage may be redundant.
        int a;cin>>a;vector<pair<int,int>> expected(a),actual;
        for(auto &p:expected)cin>>p.first>>p.second;
        if(!value[2]){
            for(int i=0;i<N;i++)if(len[i]==8){
                localBFS(i);
                for(int j=0;j<N;j++)if(len[j]==9 && distN[j]==18)actual.emplace_back(i,j);
            }
            mixed+=actual.size();for(auto p:actual)++freq[p];
        }
        assert(includes(expected.begin(),expected.end(),actual.begin(),actual.end()) && cin);
    }
    for(auto [p,n]:freq)cout<<"mixed at distance 18 "<<p.first<<" "<<p.second<<" "<<n<<std::endl;
    cout<<"PASS marked witnesses m=1,2,3: "<<witnesses[1]<<' '<<witnesses[2]<<' '<<witnesses[3]
        <<" balanced cuts "<<balanced<<" mixed pairs "<<mixed<<" marked searches "<<searches
        <<" local searches "<<localCalls<<'\n';
}
