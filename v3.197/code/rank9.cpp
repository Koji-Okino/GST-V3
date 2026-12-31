// GST v3.197. Read e m q i j r k. Emit the same seven fields, mask and determinant.
// Adapted from GST v3.196 rank8.cpp. See NINTH.md for the recurrence.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace {
using I = std::int64_t;
using Parts = std::vector<int>;
using Slots = std::vector<Parts>;
constexpr int limit=6630;
#ifdef GST_TEN
constexpr int tail=27, columns=30, nmax=18;
#else
constexpr int tail=23, columns=22, nmax=15;
#endif

// Generate partitions directly as nonincreasing tuples.
void generate(Parts &u, int k, int least, int cap, Slots &out){
    if(k==0){ out.push_back(u); return; }
    for(int j=least;j<=std::min(cap,k);++j){
        u.push_back(j);
        generate(u,k-j,least,j,out);
        u.pop_back();
    }
}
Slots partitions(int minPart, int maxWeight, int parity=-1){
    Slots out;
    Parts u;
    for(int k=0;k<=maxWeight;++k)
        if(parity<0 || k%2==parity) generate(u,k,minPart,k,out);
    return out;
}

// G(y_2^a product y_l) with a determined by z=r-2a.
// Use the derivation sending v_i to (v_i-x)^(h+1)-(-x)^(h+1).
// Each expression is a sum of earlier values times (c + k*r + l*s + m*N).
using Factor=std::array<int,4>;
struct Node {
    int z;
    std::map<int,Factor> coeff;
};
struct Plan {
    std::vector<Node> sequence;
    std::map<std::pair<int,Parts>,int> saved;
    std::vector<std::vector<int>> indices;

    int encode(int z,Parts u){
        if(std::find(u.begin(),u.end(),1)!=u.end())return -1;
        z-=2*std::count(u.begin(),u.end(),2);
        u.erase(std::remove_if(u.begin(),u.end(),[](int j){return j<3;}),u.end());
        std::sort(u.begin(),u.end());
        int padding=z-std::accumulate(u.begin(),u.end(),0);
        assert(padding>=0 && z<=tail);
        const auto key=std::make_pair(z,u);
        if(saved.count(key))return saved.at(key);
        Node node{z,{}};
        if(!u.empty()){
            int h=u.front()-2;
            u.erase(u.begin());
            auto term = [&](Parts t,int i,int j,Factor v){
                t.push_back(i); t.push_back(j);
                int w=encode(z-2,t);
                if(w<0)return;
                auto &co=node.coeff[w];
                for(int l=0;l<4;++l)co[l]+=v[l];
            };
            for(int b=0;b<=h;++b){
                int sign=(h-b)%2 ? -1 : 1;
                term(u,b,0,{0,sign,sign,-sign});
                term(u,b,h-b,{0,0,0,1});
            }
            term(u,h,0,{h+1,0,-h-1,0});
            term(u,0,0,{(h%2?1:-1)*(h+1+padding),0,0,0});
            if(padding)term(u,h+1,0,{-padding,0,0,0});
            for(int l=0;l<int(u.size());++l){
                Parts rest=u;
                int j=u[l];
                rest.erase(rest.begin()+l);
                term(rest,j+h,0,{-j,0,0,0});
                term(rest,j-1,h+1,{j,0,0,0});
            }
            assert(!node.coeff.empty());
        }
        int id=int(sequence.size());
        sequence.push_back(std::move(node));
        saved[key]=id;
        return id;
    }
    Plan(int n,int parity,int nrows){
        auto rows=partitions(3,nmax,(parity+n)%2);
        auto cols=partitions(2,n);
        assert(nrows<=int(rows.size()) && cols.size()==columns);
        for(int l=0;l<nrows;++l){
            Parts row;
            int z=n+std::accumulate(rows[l].begin(),rows[l].end(),0);
            for(Parts c:cols){
                c.insert(c.end(),rows[l].begin(),rows[l].end());
                row.push_back(encode(z,c));
            }
            indices.push_back(row);
        }
    }
};

template<int prime> struct Verify {
    static int mod(I x){
        x%=prime;
        return int(x<0 ? x+prime : x);
    }
    static int reciprocal(I val){
        assert(val>0 && val<prime);
        I result=1;
        for(int exponent=prime-2;exponent;exponent/=2){
            if(exponent%2)result=(result*val)%prime;
            val=val*val%prime;
        }
        return int(result);
    }
    int inv[limit+2]{};
    Verify(){
        for(int i=1;i<=limit+1;++i){
            inv[i]=reciprocal(i);
            assert(I(inv[i])*i%prime==1);
        }
    }
    // Store F_{a,b} with beta=1 in (24) of GST v3.195.
    // Divide each positive column by b, retaining the coefficient b+1.
    // Recover G(y_2^a) only at the short list of requested degrees.
    std::array<int,tail+1> powers(int e,int m,int r) const {
        std::array<int,tail+1> out{};
        int x[83]{}, y[83]{}, u[83]{};
        int *prev=x,*curr=y;
        int scale=1;
        for(int b=1;b<=e;++b)u[b]=(e+1-b)*(r-m*(b-1));
        for(int d=r;d>=0;d-=2){
            if(d==r)curr[0]=1;
            else{
                curr[0]=mod(I(e-1)*(d+1)*(d+2)*prev[0]-2*I(inv[e])*prev[2]);
                scale=mod(I(scale)*inv[d+1]);
                scale=mod(I(scale)*inv[d+2]);
            }
            for(int b=1;b<=std::min(e,d);++b){
                I t=I(u[b])*curr[b-1]-(r-d)*(I(e-b)*(d+2-b)*prev[b]-I(b+1)*prev[b+1]);
                curr[b]=mod(I(inv[b])*mod(t));
            }
            if(d<=tail)out[d]=mod(I(scale)*curr[0]);
            std::swap(curr,prev);
        }
        return out;
    }
    std::pair<I,int> select(const Plan &plan,int e,int m,int r,
                              std::vector<int> *entries=nullptr) const {
        std::vector<int> values;
        values.reserve(plan.sequence.size());
        auto base=powers(e,m,r);
        for(const auto &node:plan.sequence){
            assert(r>=node.z && (r-node.z)%2==0);
            if(node.coeff.empty()){
                values.push_back(base[node.z]);
                continue;
            }
            I sum=0;
            for(const auto &entry:node.coeff){
                const Factor &f=entry.second;
                I coeff=f[0]+f[1]*r+f[2]*(e+m)+f[3]*(e*m);
                sum+=coeff*values.at(entry.first);
            }
            values.push_back(mod(I(mod(sum))*inv[r-node.z+2]));
        }
        // Capture all rows before elimination, including unused rows.
        if(entries){
            entries->clear();
            for(const auto &row:plan.indices)
                for(int id:row)entries->push_back(values.at(id));
        }
        // Scan rows in order. A nonzero residual supplies a new pivot.
        // Store the normalized row under its pivot column. Track inversions
        // of the pivot columns to get the determinant in the input order.
        int matrix[columns][columns]{},det=1,count=0; I mask=0;
        for(int i=0;i<int(plan.indices.size());++i){
            int row[columns];
            for(int j=0;j<columns;++j)row[j]=values.at(plan.indices[i][j]);
            for(int j=0;j<columns;++j){
                if(!row[j])continue;
                if(matrix[j][j]){
                    for(int k=j+1;k<columns;++k)
                        row[k]=mod(row[k]-I(row[j])*matrix[j][k]);
                    continue;
                }
                int scale=reciprocal(row[j]);
                for(int k=j;k<columns;++k)matrix[j][k]=mod(I(row[k])*scale);
                det=mod(I(det)*row[j]);
                for(int k=j+1;k<columns;++k)if(matrix[k][k])det=prime-det;
                mask|=I(1)<<i;
                if(++count==columns)return {mask,det};
                break;
            }
        }
        return {0,0};
    }
    void run() const {
        constexpr int nrows=26;
        Plan plans[2]={{8,0,nrows},{8,1,nrows}};
        int e,m,q,i,j,r,k;
        while(std::cin>>e>>m>>q>>i>>j>>r>>k){
            assert(e>9 && e<=81 && e<m && m<=129 && std::gcd(e,m)==1);
            assert(m<q && r==e*m-e-m-q && r>=42 && r<=6630 && r==i*e+j*m);
            assert(i>=0 && j>=0 && k==(i+1)*(j+1) && k>=9);
            auto [mask,det]=select(plans[r%2],e,m,r);
            assert(det!=0);
            std::cout<<e<<'\t'<<m<<'\t'<<q<<'\t'<<i<<'\t'<<j<<'\t'<<r
                     <<'\t'<<k<<'\t'<<mask<<'\t'<<det<<'\n';
        }
        assert(std::cin.eof());
    }
};
} // namespace

#ifndef GST_COMPARE_9
int main(){
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Verify<1000000007>().run();
}
#endif
