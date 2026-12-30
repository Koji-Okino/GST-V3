// Recheck the exact selected minors in moments193.log via [5, (5)].
// Expand centered rows by the binomial theorem. Use shifted columns
// x^(5-|v|) M_v. The change is unit triangular in increasing weight.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using Wide = int64_t;
constexpr int p = 65537;
int red(Wide t){ return ((t % p) + p) % p; }
int inv(int x){
    assert(x);
    int y = 1; // p-2 = 2^16-1
    for(int i=0; i<16; i++){
        y=red(Wide(y)*x);
        x=red(Wide(x)*x);
    }
    return y;
}
int choose[100][100],recip[100];
using Key = string;
using Batch = array<int,48>;
int wt(const Key& k){return accumulate(k.begin(),k.end(),0);}
struct Cert{int e,m,q,i,j,r,k,nrow,rk,minor; array<int,7> which;};
vector<Cert> jobs;
int r;
unordered_map<Key,Batch> cache;

// Suppress padding powers of x=M1. Each key is a decreasing list of
// indices >=2. Evaluate (5) on the whole batch with a common r, with
// the split sum and the join sum accumulated separately.
const Batch& G(const Key& key){
    auto pos=cache.find(key);
    if(pos!=cache.end())return pos->second;
    if(key.empty()){
        Batch one;
        one.fill(1);
        return cache.emplace(key,one).first->second;
    }
    int h=key.front()-1, w=wt(key);
    Key B=key.substr(1);
    auto lower=[&](int a,int b)->const Batch&{
        auto t=B;
        for(int l:{a,b})
            if(l>1)t.insert(lower_bound(t.begin(),t.end(),l,greater<int>()),char(l));
        return G(t);
    };
    const Batch& linear=lower(h,0);
    array<Wide,48> split={},join={};
    for(int a=1;a<h;a++){
        auto& z=lower(a,h-a);
        for(size_t u=0;u<jobs.size();++u)split[u]+=z[u];
    }
    for(size_t l=0;l<B.size();){
        size_t t=B.find_first_not_of(B[l],l);
        if(t==Key::npos)t=B.size();
        Key tkey=B;
        tkey.erase(l,1);
        tkey.insert(tkey.begin(),char(B[l]+h));
        auto& z=G(tkey);
        for(size_t u=0;u<jobs.size();++u)join[u]+=Wide(t-l)*B[l]*z[u];
        l=t;
    }
    Batch out={};
    assert(w<=r);
    for(size_t u=0;u<jobs.size();u++){
        int e=jobs[u].e,m=jobs[u].m;
        // e*m<=575, e+m<=50, w<=97. Each sum uses fewer than
        // 100 copies counted with multiplicity. Wide suffices.
        Wide v=(e*m+r-h*(e+m))*Wide(linear[u])+e*m*split[u]-join[u];
        out[u]=red(v*recip[r-w+1]);
    }
    return cache.emplace(key,out).first->second;
}
vector<Key> parts(int n,int m,int start) {
    if(!n)return {""};
    vector<Key> result;
    for(int i=start;i<=min(n,m);i++)
        for(auto a:parts(n-i,i,start))result.push_back(char(i)+a);
    return result;
}
map<Key,int> tail_terms(const Key& row){
    map<Key,int> poly={{"",1}};
    for(int j:row){
        map<Key,int> ret;
        for(auto& entry:poly)for(int k=0;k<=j;k++){
            Key t=entry.first;
            if(k>1)t.insert(lower_bound(t.begin(),t.end(),k,greater<int>()),char(k));
            ret[t]=red(ret[t]+Wide(choose[j][k])*((j-k)%2?-1:1)*entry.second);
        }
        poly.swap(ret);
    }
    return poly;
}
vector<Key> columns;
int run(){
    vector<Key> rows;
    for(int t=0;t<=11;t++)if((r-5-t)%2==0)
        for(auto& v:parts(t,t,3))rows.push_back(v);
    assert(jobs.size()<=48);
    cache.clear();
    vector<array<array<int,7>,7>> matrices(jobs.size());
    for(int row=0;row<int(rows.size());++row){
        bool used=false;
        for(auto& j:jobs)for(int k:j.which)used|=(k==row+1);
        if(!used)continue;
        auto P=tail_terms(rows[row]);
        int twos=(r-5-wt(rows[row]))/2;
        for(int a=0;a<7;a++){
            array<Wide,48> sums={};
            for(auto& entry:P){
                Key k=entry.first+columns[a];
                sort(k.rbegin(),k.rend());
                // y2^twos = (M2-x^2)^twos. Each tail has weight <=11.
                for(int t=0;t<=twos;t++,k+=char(2)){
                    Wide c=red(Wide(entry.second)*choose[twos][t]*((twos-t)%2?-1:1));
                    auto& vals=G(k);
                    for(size_t u=0;u<jobs.size();u++)sums[u]+=c*vals[u];
                }
            }
            for(size_t u=0;u<jobs.size();u++)for(int b=0;b<7;b++)
                if(jobs[u].which[b]==row+1)matrices[u][b][a]=red(sums[u]);
        }
    }
    for(size_t u=0;u<jobs.size();u++){
        auto A=matrices[u];
        int det=1;
        for(int i=0;i<7;i++){
            int z=i;
            while(z<7&&!A[z][i])++z;
            assert(z<7);
            if(i!=z){swap(A[i],A[z]);det=-det;}
            det=red(Wide(det)*A[i][i]);
            int scale=inv(A[i][i]);
            for(int j=i+1;j<7;j++){
                int b=red(Wide(scale)*A[j][i]);
                for(int k=i;k<7;k++)A[j][k]=red(Wide(A[j][k])-Wide(b)*A[i][k]);
            }
        }
        assert(det==jobs[u].minor);
    }
    cout<<"r="<<r<<" cases="<<jobs.size()<<" distinct moments="<<cache.size()<<" OK"<<endl;
    return jobs.size();
}
int main(){
    for(int i=1;i<100;i++){
        recip[i]=inv(i);
        assert(red(Wide(i)*recip[i])==1);
    }
    for(int i=0;i<100;i++){
        choose[i][0]=1;
        for(int j=1;j<=i;j++)choose[i][j]=red(choose[i-1][j]+choose[i-1][j-1]);
    }
    for(int i=0;i<=5;i++)for(auto& v:parts(i,i,2))columns.push_back(v);
    assert(columns.size()==7);
    int count=0;
    string line;
    getline(cin,line);
    assert(line.find("Prime 65537 ")==0);
    getline(cin,line);
    while(getline(cin,line)){
        Cert c;
        istringstream s(line);
        if(!(s>>c.e>>c.m>>c.q>>c.i>>c.j>>c.r>>c.k>>c.nrow>>c.rk>>c.minor))break;
        assert(7<=c.e&&c.e<c.m&&c.e*c.m<=575&&c.e+c.m<=50);
        assert(c.r>=81&&c.r<=97&&c.r==c.e*c.m-c.e-c.m-c.q&&c.r==c.e*c.i+c.m*c.j);
        assert(c.rk==7&&c.minor>0&&c.minor<p&&c.nrow==(c.r%2?12:14));
        int prev=0;
        for(auto& k:c.which){
            s>>k;
            assert(s&&prev<k&&k<=c.nrow);
            prev=k;
        }
        if(c.r!=r&&!jobs.empty()){
            assert(c.r>r);
            count+=run();
            jobs.clear();
        }
        r=c.r;
        jobs.push_back(c);
    }
    count+=run();
    assert(count==554);
    cout<<"Matched all "<<count<<" minors modulo 65537."<<endl;
}
