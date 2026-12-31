// GST v3.199. Direct recurrence v3.195 (24), beta=1.
#include "center.hpp"
using namespace std;
using U=uint64_t;
using T=uint32_t;
constexpr int P=2147483647;
constexpr int K=16;
using Tab=Verify<P>::Table;
struct Case {int e,m,q,i,j,r,k;int64_t mask=0;int det=0;};
static inline T red(U x){
    U t=(x&P)+(x>>31);
    t=(t&P)+(t>>31);
    return T(t>=P?t-P:t);
}
T fat[limit+1],invfat[limit+1],iv[limit+1];
// Groups have common e. Unused slots with b>d never feed a needed slot.
void powers(Case *v[],int count,Tab out[]){
    alignas(64) T f[2][123][K]{}, pos[122][K]{}, neg[122][K]{};
    alignas(64) T r[K],d[K];
    const int e=v[0]->e;
    for(int j=0;j<K;j++){
        auto c=v[min(j,count-1)];
        assert(c->e==e);
        r[j]=c->r;
        for(int b=1;b<=e;b++){
            int h=(e+1-b)*(c->r-c->m*(b-1));
            pos[b][j]=max(0,h);neg[b][j]=max(0,-h);
        }
    }
    for(int a=0;2*a<=int(r[count-1]);a++){
        auto &prev=f[1-a%2],&curr=f[a%2];
        for(int j=0;j<K;j++){
            d[j]=max(0,int(r[j])-2*a);
            U z=U(e-1)*(d[j]+1)*(d[j]+2);
            curr[0][j]=a?red(U(2)*P*P+U(red(z))*prev[0][j]-U(2)*iv[e]*prev[2][j]):1;
        }
        for(int b=1;b<=min(e,int(d[count-1]));b++){
            for(int j=0;j<K;j++){
                const U coeff=U(2*a)*(e-b)*T(max(0,int(d[j])+2-b));
                U val=U(7100000000ULL)*P+U(pos[b][j])*curr[b-1][j]
                       +U(2*a*(b+1))*prev[b+1][j]-U(neg[b][j])*curr[b-1][j]
                       -U(coeff)*prev[b][j];
                curr[b][j]=red(U(red(val))*iv[b]);
            }
        }
        for(int j=0;j<count;j++) if(d[j]<=tail && 2*a<=int(r[j]))
            out[j][d[j]]=red(U(red(U(curr[0][j])*fat[d[j]]))*invfat[r[j]]);
    }
}
#ifndef BOTH
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    Plan p[2]={{10,0,nrows},{10,1,nrows}};
    Verify<P> engine;
    fat[0]=invfat[0]=1;
    for(int a=1;a<=limit;a++){
        iv[a]=engine.inv[a];fat[a]=red(U(fat[a-1])*a);
        invfat[a]=red(U(invfat[a-1])*iv[a]);
    }
    int e,m,q,i,j,r,k; vector<Case> cases;
    while(cin>>e>>m>>q>>i>>j>>r>>k){
        assert(12<=e&&e<=121&&e<m&&m<=191&&gcd(e,m)==1);
        assert(m<q&&r==e*m-e-m-q&&r>=62&&r<=limit&&r==i*e+j*m);
        assert(i>=0&&j>=0&&k==(i+1)*(j+1)&&k>=11);
        cases.push_back({e,m,q,i,j,r,k});
    }
    assert(cin.eof());
    vector<Case*> order;
    for(auto &c:cases)order.push_back(&c);
    sort(order.begin(),order.end(),[](auto a,auto b){
        return a->e==b->e?a->r<b->r:a->e<b->e;
    });
    for(size_t l=0;l<order.size();){
        size_t end=l+1;
        while(end<order.size()&&end-l<K&&order[end]->e==order[l]->e)end++;
        Tab vals[K]{};
        powers(&order[l],int(end-l),vals);
        for(size_t z=l;z<end;z++){
            auto &c=*order[z];
            auto a=engine.select(p[c.r%2],c.e,c.m,c.r,vals[z-l]);
            c.mask=a.first;c.det=a.second;
        }
        l=end;
    }
    for(auto &c:cases)cout<<c.mask<<'\t'<<c.det<<'\n';
}
#endif
