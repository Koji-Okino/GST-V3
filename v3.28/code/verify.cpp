// Check witnesses without any Pareto search. Every upper certificate is local.
#include "model.hpp"
#include <deque>
struct Stats{
    long long count=0,ordered=0,walks=0,steps=0,bins[4]={},at43=0;
    int peak=-1000;
};
static ifstream datafile;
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
static void verify(const Family&f,const Graph&G,int p,const CaseList&C,int mode,Stats&stats){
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
        int k=get_byte();assert(1<=k && k<=3);
        stats.bins[k]++;stats.count++;stats.ordered+=1+(p!=q);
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
        bool full=mode==0 && f.extreme(p,q,h);
        int bound=!f.special()?10:mode==1?41:full?43:42;
        if(!f.special())assert(slope==0);
        assert(intercept+41*slope < (bound+1)*wt);
        if(full){
            assert(intercept+40*slope < 43*wt);
            assert(intercept+41*slope >= 43*wt);
            stats.at43++;
        }
        int z=intercept+41*slope;
        stats.peak=max(stats.peak,z>=0?z/wt:-((-z+wt-1)/wt));
    }
}
int main(int argc,char**argv){
    assert(argc==4);
    ifstream in(argv[1]);datafile.open(argv[2],ios::binary);
    ofstream report(argv[3]);
    int n;in>>n;assert(n==89 && datafile && report);
    report<<"upper,lower,mode,cases,ordered,one,two,three,walks,steps,largest_bound,at43\n";
    long long total=0,ordered=0,ext=0,zero=0,refined=0,steps=0,walks=0;
    for(int t=0;t<n;t++){
        Model g(in);Family f(g,in);
        auto G=f.restrict_to(),Z=f.restrict_to(-3);
        Stats S[3];
        for(int p=0;p<g.n;p++){
            auto C=cases(g,p);CaseList H;
            for(auto [q,h]:C)if(f.extreme(p,q,h))H.emplace_back(q,h);
            verify(f,G,p,C,0,S[0]);
            if(f.special())verify(f,Z,p,C,1,S[1]);
            if(!H.empty())for(auto [row,d]:fix_one)verify(f,f.restrict_to(row,d),p,H,2,S[2]);
        }
        total+=S[0].count;ordered+=S[0].ordered;ext+=S[0].at43;
        zero+=S[1].count;refined+=S[2].count;
        for(int j=0;j<3;j++)if(S[j].count){
            auto &a=S[j];steps+=a.steps;walks+=a.walks;
            report<<g.u<<","<<g.v<<","<<j<<","<<a.count<<","<<a.ordered<<","<<a.bins[1]<<","<<a.bins[2]<<","<<a.bins[3]<<","<<a.walks<<","<<a.steps<<","<<a.peak<<","<<a.at43<<"\n";
        }
    }
    in>>ws;report.close();assert(in.eof() && datafile.peek()==EOF && report);
    assert(total==639158 && ordered==1270438 && ext==60 && refined==360);
    cout<<"PASS upper cases "<<total<<" ordered "<<ordered<<" zero "<<zero<<" one-digit restrictions "<<refined<<" candidates "<<ext<<"\n";
    cout<<"PASS walks "<<walks<<" steps "<<steps<<"\n";
}
