// Count 6-bit injections by successive binary splits. Input: id, number of cells, masks.
#include <gmpxx.h>
#include <sys/resource.h>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using M=uint64_t;
constexpr M X=(M(1)<<45)-1;
int pc(M x){return __builtin_popcountll(x);}
int beta(M x){return 32-__builtin_clz(pc(x)-1);}
M bit(int i){return M(1)<<i;}
struct Test {M m; int cap;};
struct Level {
    vector<Test> constraints[45];
    vector<M> equivalent;
    vector<int> order;
    unordered_map<M,mpz_class> cache;
    long long leaves=0;
    M canonical(M s)const{
        for(M t:equivalent){
            M rest=t;int n=pc(s&t);s&=~t;
            for(int i=0;i<n;i++){s|=rest&-rest;rest&=rest-1;}
        }
        return s;
    }
    void setup(int d,vector<M> cells){
        vector<M> classes{X};
        for(M m:cells){
            if(beta(m)<d)continue;
            int k=1<<(beta(m)-d);
            for(int i=0;i<45;i++)if(m&bit(i))constraints[i].push_back({m,k});
            int n=classes.size();
            for(int i=0;i<n;i++)if((classes[i]&m)&&(classes[i]&~m)){
                classes.push_back(classes[i]&m);classes[i]&=~m;
            }
        }
        for(M c:classes)if(pc(c)>1)equivalent.push_back(c);
        for(int i=0;i<45;i++){
            order.push_back(i);
            auto &v=constraints[i];
            stable_sort(v.begin(),v.end(),[](Test a,Test b){return a.cap<b.cap;});
        }
        auto score=[&](int i){int s=0;for(Test t:constraints[i])s+=32/t.cap;return s;};
        stable_sort(order.begin(),order.end(),[&](int a,int b){return score(a)>score(b);});
    }
};
struct Counter{
    Level lev[7];
    mpz_class solve(int d,M s){
        int n=pc(s);
        if(n<=1)return n?1<<(7-d):1;
        if(d==6){assert(n==2);return 2;}
        auto &l=lev[d];
        s=l.canonical(s);
        auto it=l.cache.find(s);
        if(it!=l.cache.end())return it->second;
        int idx[45],r=0;
        for(int i:l.order)if(s&bit(i))idx[r++]=i;
        mpz_class total=0;
        auto go=[&](auto&& self,int j,M x,M y)->void{
            if(j==r){
                l.leaves++;
                mpz_class z=solve(d+1,x);
                if(z!=0)total+=z*solve(d+1,y);
                return;
            }
            int i=idx[j];bool left=true,right=true;
            for(auto t:l.constraints[i]){
                if(pc(x&t.m)>=t.cap)left=false;
                if(pc(y&t.m)>=t.cap)right=false;
                if(!left&&!right)return;
            }
            if(left)self(self,j+1,x|bit(i),y);
            if(right)self(self,j+1,x,y|bit(i));
        };
        go(go,1,bit(idx[0]),0);
        total*=2;
        l.cache.emplace(s,total);
        return total;
    }
    // Count on canonical representatives, but always select on the original states.
    int label[45]={};
    void choose(int d,M s,mpz_class pos){
        if(!s){assert(pos==0);return;}
        if(d==6){
            assert(pc(s)<=2&&pos>=0&&pos<2);
            int v=int(pos.get_ui());
            while(s){label[__builtin_ctzll(s)]|=v<<5;s&=s-1;v^=1;}
            return;
        }
        auto &l=lev[d];
        int idx[45],r=0;
        for(int i:l.order)if(s&bit(i))idx[r++]=i;
        auto visit=[&](auto&& self,int j,M x,M y)->bool{
            if(j==r){
                auto u=solve(d+1,x);
                if(u==0)return false;
                auto v=solve(d+1,y);
                mpz_class size=u*v;
                if(pos>=size){pos-=size;return false;}
                for(M b=y;b;b&=b-1)label[__builtin_ctzll(b)]|=1<<(d-1);
                choose(d+1,x,pos/v);
                choose(d+1,y,pos%v);
                return true;
            }
            int i=idx[j];bool left=true,right=true;
            for(auto t:l.constraints[i]){
                if(pc(x&t.m)>=t.cap)left=false;
                if(pc(y&t.m)>=t.cap)right=false;
            }
            return (left&&self(self,j+1,x|bit(i),y))||(right&&self(self,j+1,x,y|bit(i)));
        };
        bool found=visit(visit,0,0,0);
        assert(found);
    }
    void run(int id,vector<M> cells,bool pick){
        assert(find(cells.begin(),cells.end(),X)!=cells.end());
        for(int i=1;i<=5;i++)lev[i].setup(i,cells);
        if(pick){
            mpz_class p;cin>>p;
            assert(p>=0&&p<solve(1,X));
            choose(1,X,p);
            cout<<id;
            for(int v:label)cout<<" "<<v;
            cout<<endl;
            return;
        }
        cout<<id<<" "<<solve(1,X);
        for(int d=1;d<=5;d++)cout<<" "<<lev[d].cache.size()<<" "<<lev[d].leaves;
        cout<<endl;
    }
};
int main(int argc,char **argv){
    rlimit lim{27500000000ULL,27500000000ULL};
    if(setrlimit(RLIMIT_AS,&lim))return 1;
    int id,n;
    while(cin>>id>>n){
        vector<M> cells(n);
        for(M &m:cells){cin>>m;assert(pc(m)>1 && !(m&~X));}
        Counter c;c.run(id,cells,argc==2 && string(argv[1])=="--select");
    }
}
