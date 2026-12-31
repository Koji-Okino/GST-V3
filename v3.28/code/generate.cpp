// Search for short upper certificates. Only the walks actually written need
// to be checked. Completeness and optimality of this search are unnecessary.
#include "model.hpp"
struct Label{int x,t,parent,edge; Matrix M;};
static Matrix update(const Matrix&M,Edge e,int r,int n){
    Matrix Y{};
    for(int j=0;j<=n;j++){
        int a=min(j,e.a),z=max(j,e.c);
        for(int i=0;i<=r;i++)Y[i][j]=min(M[i][a]+j-a,M[i][z+e.b-e.c]+z-j);
    }
    return Y;
}
static bool le(const Matrix&M,const Matrix&B,int r,int n){
    for(int i=0;i<=r;i++)for(int j=0;j<=n;j++)if(M[i][j]>B[i][j])return false;
    return true;
}
static ofstream out;
static void emit_byte(int n){assert(0<=n && n<256);out.put(static_cast<char>(n));}
struct Proof{
    int score=100000,dev=0;
    vector<pair<int,int>> W;
};
static void produce(const Family&f,const Graph&G,int p,const CaseList&C,int mode){
    const Model &g=f.g;
    int sp=g.H[p];
    vector<array<int,10>> D(g.n);
    vector<pair<int,int>> queue{{p,sp}};
    D[p][sp]=1;
    for(size_t i=0;i<queue.size();i++){
        auto [s,k]=queue[i];
        for(auto a:G[s]){
            int y=a.e.y,h=min(k,g.H[y]);
            if(!D[y][h]){D[y][h]=1+D[s][k];queue.emplace_back(y,h);}
        }
    }
    vector<vector<int>> L(g.n);
    Matrix X{};
    for(int i=0;i<=sp;i++)for(int j=0;j<=sp;j++)X[i][j]=abs(i-j);
    vector<Label> Q{{p,0,-1,-1,X}};
    vector<vector<int>> bucket(100);
    bucket[0].push_back(0);
    for(int t=0;t<100;t++)for(int id:bucket[t]){
        auto z=Q[id];
        auto &front=L[z.x];
        if(any_of(front.begin(),front.end(),[&](int i){return le(Q[i].M,z.M,sp,g.H[z.x]);}))continue;
        front.push_back(id);
        for(int j=0;j<(int)G[z.x].size();j++){
            auto a=G[z.x][j]; auto e=a.e;
            auto Y=update(z.M,e,sp,g.H[e.y]);
            auto &dest=L[e.y];
            if(any_of(dest.begin(),dest.end(),[&](int i){return le(Q[i].M,Y,sp,g.H[e.y]);}))continue;
            assert(t+a.price<100);
            bucket[t+a.price].push_back(Q.size());
            Q.push_back({e.y,t+a.price,id,j,Y});
        }
    }
    for(auto [q,h]:C){
        int nt=g.H[q],rho=D[q][h]-1;assert(rho>=0);
        bool hard=mode==0 && f.extreme(p,q,h);
        int target=!f.special()?10:mode==1?41:42;
        auto& all=L[q];
        Matrix B{};
        for(int i=0;i<=sp;i++)for(int j=0;j<=nt;j++){
            int b=g.D[h][g.V[p][i]][g.V[q][j]];assert(b>=0);B[i][j]=b;
        }
        Proof proof;
        auto test=[&](int x,int a,int y,int b,int z,int c){
            int dev=0,n=a+b+c;
            int sum=a*Q[x].t+b*Q[y].t+c*Q[z].t-n*rho;
            for(int i=0;i<=sp;i++)for(int j=0;j<=nt;j++)
                dev=max(dev,a*Q[x].M[i][j]+b*Q[y].M[i][j]+c*Q[z].M[i][j]-n*B[i][j]);
            if(!f.special() && dev)return;
            int score=(sum+41*dev)/n;
            if(score<proof.score){
                proof.score=score;proof.dev=dev;
                proof.W={{x,a}};
                if(b)proof.W.emplace_back(y,b);
                if(c)proof.W.emplace_back(z,c);
            }
        };
        for(int x:all)test(x,1,x,0,x,0);
        if(proof.score>target)for(int x:all)for(int y:all)if(x!=y)
            for(int k=1;k<=4;k++)test(x,k,y,1,x,0);
        if(proof.score>target)for(int x:all)for(int y:all)for(int z:all)if(x<y && y<z){
            test(x,1,y,1,z,1);
            if(proof.score>target){
                test(x,3,y,3,z,1);test(x,3,y,1,z,3);test(x,1,y,3,z,3);
            }
            if(proof.score<=target)break;
        }
        if(proof.score>target+int(hard)){
            cerr<<"missing proof "<<g.u<<" "<<g.v<<" "<<p<<" "<<q<<" "<<h<<" "<<proof.score<<"\n";
            exit(1);
        }
        emit_byte(int(proof.W.size()));
        for(auto [id,a]:proof.W){
            vector<int> path;
            for(int t=id;t!=0;t=Q[t].parent)path.push_back(Q[t].edge);
            emit_byte(a);emit_byte(int(path.size()));
            for(auto it=path.rbegin();it!=path.rend();it++)emit_byte(*it);
        }
    }
}
int main(int argc,char**argv){
    assert(argc==3);ifstream in(argv[1]);out.open(argv[2],ios::binary);
    int n;in>>n;assert(n==89 && out);
    for(int i=0;i<n;i++){
        Model g(in);Family f(g,in);
        auto G=f.restrict_to(),Z=f.restrict_to(-3);
        for(int p=0;p<g.n;p++){
            auto C=cases(g,p);CaseList H;
            for(auto [q,h]:C)if(f.extreme(p,q,h))H.emplace_back(q,h);
            produce(f,G,p,C,0);
            if(f.special())produce(f,Z,p,C,1);
            if(!H.empty())for(auto [row,d]:fix_one)produce(f,f.restrict_to(row,d),p,H,2);
        }
    }
    in>>ws;out.close();assert(in.eof() && out);
    cout<<"PASS regenerated upper certificates\n";
}
