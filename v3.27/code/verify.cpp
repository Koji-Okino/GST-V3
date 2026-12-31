// No work queue or use of the generation algorithm. Reconstruct every
// witness, check the closure inequalities, then examine supports.
#include "model.hpp"
#include <string>
struct Node{int x,h;Matrix A;};
using List=vector<Matrix>;
using Signature=vector<int>;
map<Signature,Count> signatures;
Count records=0,kept=0,arcs=0,trees=0;
struct Stats{
    Count ok=0,pairs=0,triples=0,bins[10]={},cells=0,front=0;
    int max_types=0;
};
static bool below(const Matrix &A,const Matrix &B,int r,int n){
    for(int j=n;j>=0;j--) for(int i=r;i>=0;i--) if(A[i][j]>B[i][j])return false;
    return true;
}
// A cost row is 1-Lipschitz. On each side it suffices to compare the
// legal image nearest the requested column. This retains both sides.
static Matrix cones(const Matrix &A,Edge e,int r,int n){
    Matrix Y{};
    for(int j=0;j<=n;j++){
        int l=min(j,e.a),s=max(j,e.c);
        for(int i=0;i<=r;i++)
            Y[i][j]=min(A[i][l]+j-l,A[i][s+e.b-e.c]+s-j);
    }
    return Y;
}
static int bits(int x){int n=0;while(x){x&=x-1;n++;}return n;}
static ostream *square;
static void support(const Model &g,int p,int q,int h,const List &F,Stats &a){
    int k=int(F.size());assert(k>=1 && k<=(h?4:9));
    int full=(1<<k)-1;
    a.bins[k]++;a.front+=k;
    Signature masks;
    for(int i=0;i<=g.H[p];i++)for(int j=0;j<=g.H[q];j++){
        int val=100,mask=0;
        for(int b=0;b<k;b++){
            int y=F[b][i][j];
            if(y<val){val=y;mask=0;}
            if(y==val)mask|=1<<b;
        }
        if(h)assert(val==g.D[h][g.V[p][i]][g.V[q][j]]);
        assert(mask);a.cells++;
        if(mask!=full)masks.push_back(mask);
    }
    sort(masks.begin(),masks.end());
    masks.erase(unique(masks.begin(),masks.end()),masks.end());
    int z=int(masks.size()); assert(z<=11);
    a.max_types=max(a.max_types,z);
    // Intersection table for all subsets of distinct nontrivial success masks.
    int inter[2048]; inter[0]=full;
    bool pair=false,triple=false;
    for(int i=0;i<z;i++)for(int t=0;t<(1<<i);t++){
        int u=t|(1<<i);
        inter[u]=inter[t]&masks[i];
        if(inter[u])continue;
        bool minimal=true;
        for(int j=0;j<=i;j++)if((u&(1<<j)) && !inter[u^(1<<j)]){minimal=false;break;}
        if(minimal){
            int b=bits(u);
            assert(b==2 || b==3);
            if(b==2)pair=true;else triple=true;
        }
    }
    assert((k==1)==(z==0));assert((k>1)==pair);
    if(triple && h==g.levels.front())*square<<g.u<<" "<<g.v<<" "<<p<<" "<<q<<"\n";
    if(triple)a.triples++;else if(pair)a.pairs++;else a.ok++;
    masks.insert(masks.begin(),{k,triple?3:pair?2:0});
    signatures[masks]++;
}
static void check_root(const Model &g,int p,istream &in,map<int,Stats> &stat){
    uint32_t n=get32(in);
    assert(n>0 && n<=(1u<<23));trees++;records+=n;
    vector<Node> W(n);
    vector<array<List,10>> L(g.n);
    const int r=g.H[p];
    for(uint32_t t=0;t<n;t++){
        uint32_t word=get32(in),b=(word&~surviving)>>8,j=word&255;
        auto &w=W[t];
        if(!t){
            assert(!b && !j);
            w.x=p;w.h=r;
            for(int i=0;i<=r;i++)for(int l=0;l<=r;l++)w.A[i][l]=abs(i-l);
        }else{
            assert(b<t);const auto &prev=W[b];
            assert(j<g.G[prev.x].size());
            auto e=g.G[prev.x][j];
            w.x=e.y;w.h=min(prev.h,g.H[e.y]);
            w.A=cones(prev.A,e,r,g.H[w.x]);
        }
        if(word&surviving){L[w.x][w.h].push_back(w.A);kept++;}
    }
    auto covered=[&](int x,int h,const Matrix &B){
        for(auto &C:L[x][h])if(below(C,B,r,g.H[x]))return true;
        return false;
    };
    assert(covered(p,r,W[0].A));
    for(int q=0;q<g.n;q++){
        int l=g.H[q];
        List pool;
        for(int h:g.levels){
            auto &F=L[q][h];
            assert(F.empty()==(h>min(r,l)));
            if(F.empty())continue;
            for(auto &A:F){
                for(auto &B:F)if(&A!=&B)assert(!below(A,B,r,l));
                for(auto e:g.G[q]){
                    Matrix Y=cones(A,e,r,g.H[e.y]);
                    assert(covered(e.y,min(h,g.H[e.y]),Y));
                    arcs++;
                }
                pool.push_back(A);
            }
            support(g,p,q,h,F,stat[h]);
        }
        List F;
        for(size_t i=0;i<pool.size();i++){
            bool keep=true;
            for(size_t j=0;j<pool.size();j++)
                if(i!=j && below(pool[j],pool[i],r,l) && (j<i||pool[j]!=pool[i])){keep=false;break;}
            if(keep)F.push_back(pool[i]);
        }
        support(g,p,q,0,F,stat[0]);
    }
}
int main(int argc,char**argv){
    assert(argc==6);
    ofstream out(argv[5]);assert(out);square=&out;
    ifstream model(argv[1]),in(argv[2],ios::binary);
    ofstream tab(argv[3]),sig(argv[4]);
    int n;model>>n;assert(n==89 && in && tab && sig);
    tab<<"upper,lower,height,settings,paths,h,all,pairs_only,has_triple,cells,matrices,max_types";
    for(int i=1;i<=9;i++)tab<<",size"<<i;
    tab<<"\n";
    for(int t=0;t<n;t++){
        Model g(model);
        map<int,Stats> results;
        for(int p=0;p<g.n;p++)check_root(g,p,in,results);
        for(auto &[h,z]:results){
            tab<<g.u<<","<<g.v<<","<<g.levels.back()<<","<<g.weight<<","<<g.n<<","<<h<<","
               <<z.ok<<","<<z.pairs<<","<<z.triples<<","<<z.cells<<","<<z.front<<","<<z.max_types;
            for(int j=1;j<=9;j++)tab<<","<<z.bins[j];
            tab<<"\n";
        }
    }
    for(auto &[a,count]:signatures){
        sig<<count;for(int x:a)sig<<" "<<x;sig<<"\n";
    }
    model>>ws;assert(model.eof() && in.peek()==EOF);
    tab.close();sig.close();out.close();assert(tab && sig && out);
    cout<<"PASS witness trees "<<trees<<" nodes "<<records<<" retained "<<kept<<" closure tests "<<arcs<<" signatures "<<signatures.size()<<"\n";
}
