// Check witnesses without any Pareto search. Every upper certificate is local.
#include "model.hpp"
#include <deque>
struct Stats{
    long long count=0,ordered=0,walks=0,steps=0,bins[4]={},sent=0;
    int peak=-1000;
};
static ifstream datafile;
static ofstream special;
static int get_byte(){int x=datafile.get();assert(0<=x && x<=255);return x;}
static Matrix step(const Matrix& A,Edge e,int len,int cols){
    Matrix M{};
    for(int i=0;i<=len;i++){
        auto &v=M[i];
        for(int j=0;j<=cols;j++)v[j]=j<=e.a?A[i][j]:j<e.c?99:A[i][j+e.b-e.c];
        for(int j=1;j<=cols;j++)v[j]=min<int>(v[j],v[j-1]+1);
        for(int j=cols-1;j>=0;j--)v[j]=min<int>(v[j],v[j+1]+1);
    }
    return M;
}
static void verify(const Family&f,const Graph&G,int p,const CaseList&C,Stats&stats){
    const Model &g=f.g;
    const int a=g.H[p];
    // Reverse path lengths are not needed. BFS tracks the running minimum.
    vector<array<int,10>> d(g.n);
    for(auto& r:d)r.fill(-1);
    d[p][a]=0;
    deque<pair<int,int>> todo{{p,a}};
    while(!todo.empty()){
        auto [x,h]=todo.front();todo.pop_front();
        for(const auto &arc:G[x]){
            int y=arc.e.y,k=min(h,g.H[y]);
            if(d[y][k]<0){d[y][k]=d[x][h]+1;todo.emplace_back(y,k);}
        }
    }
    Matrix root{};
    for(int i=0;i<=a;i++)for(int j=0;j<=a;j++)root[i][j]=abs(i-j);
    for(auto [q,h]:C){
        int b=g.H[q],rho=d[q][h];assert(rho>=0);
        int k=get_byte(); assert(k<=3);
        stats.count++;stats.ordered+=1+(p!=q);
        if(!k){
            assert(f.special() && p<q && h+1==g.levels.back() && a==h+1 && b==a);
            special<<g.v<<" "<<p<<" "<<q<<" "<<h<<" "<<rho<<"\n";
            stats.sent++; continue;
        }
        stats.bins[k]++;
        int wt=0,intercept=0,A[10][10]={};
        for(int t=0;t<k;t++){
            int w=get_byte(),n=get_byte();assert(w>0);wt+=w;
            int x=p,cost=0;
            Matrix M=root;
            stats.walks++;stats.steps+=n;
            for(int m=0;m<n;m++){
                int j=get_byte();assert(j<int(G[x].size()));
                auto arc=G[x][j];
                cost+=arc.price;
                x=arc.e.y;
                M=step(M,arc.e,a,g.H[x]);
            }
            assert(x==q);
            intercept+=w*(cost-rho);
            for(int i=0;i<=a;i++)for(int j=0;j<=b;j++)A[i][j]+=w*M[i][j];
        }
        assert(1<=wt && wt<=7);
        int slope=0;
        for(int i=0;i<=a;i++)for(int j=0;j<=b;j++){
            int target=g.D[h][g.V[p][i]][g.V[q][j]];assert(target>=0);
            slope=max(slope,A[i][j]-wt*target);
        }
        int bound=f.special()?39:10;
        if(!f.special())assert(slope==0);
        assert(intercept+41*slope < (bound+1)*wt);
        int z=intercept+41*slope;
        stats.peak=max(stats.peak,z>=0?z/wt:-((-z+wt-1)/wt));
    }
}
int main(int argc,char**argv){
    assert(argc==5);
    ifstream in(argv[1]);datafile.open(argv[2],ios::binary);
    ofstream report(argv[3]); special.open(argv[4]);
    int n;in>>n;assert(n==89 && datafile && report && special);
    report<<"upper,lower,cases,ordered,one,two,three,walks,edges,largest_certified,sent\n";
    long long total=0,ordered=0,ext=0,steps=0,walks=0;
    for(int t=0;t<n;t++){
        Model g(in);Family f(g,in);
        auto G=f.priced();
        Stats a;
        for(int p=0;p<g.n;p++)verify(f,G,p,cases(g,p),a);
        total+=a.count;ordered+=a.ordered;ext+=a.sent;steps+=a.steps;walks+=a.walks;
        report<<g.u<<","<<g.v<<","<<a.count<<","<<a.ordered<<","<<a.bins[1]<<","<<a.bins[2]<<","<<a.bins[3]<<","<<a.walks<<","<<a.steps<<","<<a.peak<<","<<a.sent<<"\n";
    }
    in>>ws;report.close();special.close();assert(in.eof() && datafile.peek()==EOF && report && special);
    assert(total==639158 && ordered==1270438 && ext==2547);
    cout<<"PASS upper cases "<<total<<" ordered "<<ordered<<" certified "<<total-ext<<" sent "<<ext<<"\n";
    cout<<"PASS walks "<<walks<<" edges "<<steps<<"\n";
}
