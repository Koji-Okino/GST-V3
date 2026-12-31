// Construct finite witness forests. Labels need not record walk length.
#include "model.hpp"
struct Label{int x,h;Matrix M;uint32_t code;};
static bool no_more(const Matrix &A,const Matrix &B,int rows,int cols){
    for(int i=0;i<rows;i++) for(int j=0;j<cols;j++)
        if(A[i][j]>B[i][j])return false;
    return true;
}
static Matrix propagate(const Matrix &M,Edge e,int rows,int cols){
    Matrix C{};
    for(int i=0;i<rows;i++){
        auto &r=C[i];
        for(int j=0;j<cols;j++)
            r[j]=j<=e.a ? M[i][j] : (j<e.c ? 99 : M[i][j+e.b-e.c]);
        for(int j=1;j<cols;j++)r[j]=min<int>(r[j],r[j-1]+1);
        for(int j=cols-2;j>=0;j--)r[j]=min<int>(r[j],r[j+1]+1);
    }
    return C;
}
static void generate(const Model &g,int p,ostream &out){
    int rows=g.H[p]+1;
    Matrix M{};
    for(int i=0;i<rows;i++)for(int j=0;j<rows;j++)M[i][j]=abs(i-j);
    vector<array<vector<int>,10>> L(g.n);
    L[p][g.H[p]].push_back(0);
    vector<Label> A{{p,g.H[p],M,surviving}};
    for(size_t head=0;head<A.size();head++){
        auto z=A[head];
        if(!(z.code&surviving))continue;
        for(size_t j=0;j<g.G[z.x].size();j++){
            auto e=g.G[z.x][j];
            int cols=g.H[e.y]+1,h=min(z.h,g.H[e.y]);
            Matrix B=propagate(z.M,e,rows,cols);
            auto &f=L[e.y][h];
            if(any_of(f.begin(),f.end(),[&](int l){return no_more(A[l].M,B,rows,cols);}))continue;
            f.erase(remove_if(f.begin(),f.end(),[&](int l){
                if(!no_more(B,A[l].M,rows,cols))return false;
                A[l].code &= ~surviving;
                return true;
            }),f.end());
            assert(A.size()<(1u<<23));
            f.push_back(int(A.size()));
            A.push_back({e.y,h,B,surviving|(uint32_t(head)<<8)|uint32_t(j)});
        }
    }
    put32(out,uint32_t(A.size()));
    for(const auto &x:A)put32(out,x.code);
}
int main(int argc,char **argv){
    assert(argc==3);
    ifstream in(argv[1]);ofstream out(argv[2],ios::binary);
    int num=0;in>>num;assert(num==89 && out);
    for(int t=0;t<num;t++){
        Model g(in);
        for(int p=0;p<g.n;p++)generate(g,p,out);
    }
    in>>ws;assert(in.eof());
    out.close();assert(out);
}
