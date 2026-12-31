// Supplementary verification of the selected minors for GST v3.195.
// Compile with g++ -O3 -std=c++17 code/cross195.cpp -o /tmp/cross195
// Run from the extracted root, with argument 65537 or 1000000007.
// Both primes use the same TSV witnesses. See the accompanying derivation.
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
constexpr int limit=2400;
constexpr int tail=24;
constexpr int columns=11;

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
        auto rows=partitions(3,15,(parity+n)%2);
        auto cols=partitions(2,n);
        assert(nrows<=int(rows.size()) && cols.size()<=columns);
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
    // Normalize (24) by r falling (2a+b). Descending d = r-2a.
    std::array<int,tail+1> powers(int e,int m,int r) const {
        std::array<int,tail+1> out{};
        std::array<int,51> prev{},curr{};
        const int two=mod(2LL*inv[e]);
        for(int d=r;d>=0;d-=2){
            curr[0]=(d==r) ? 1 : mod((e-1LL)*prev[0]-I(two)*prev[2]);
            for(int b=1;b<=std::min(e,d);++b){
                I first=I(e-b+1)*(r-m*(b-1))*curr[b-1];
                I diff=I(e-b)*prev[b]-I(b+1)*prev[b+1];
                I numerator=mod(first-(r-d)*diff);
                I scale=I(inv[b])*inv[d+1-b]%prime;
                curr[b]=int(numerator*scale%prime);
            }
            if(d<=tail)out[d]=curr[0];
            curr.swap(prev);
        }
        return out;
    }
    int determinant(const Plan &plan,int e,int m,int r,int mask) const {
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
        int matrix[columns][columns]{};
        int size=int(plan.indices[0].size()), count=0;
        assert(mask>0 && mask<(1<<plan.indices.size()));
        for(int i=0;i<int(plan.indices.size());++i){
            if((mask>>i)&1){
                assert(count<size);
                for(int j=0;j<size;++j)matrix[count][j]=values.at(plan.indices[i][j]);
                ++count;
            }
        }
        assert(count==size);
        int det=1;
        for(int j=0;j<size;++j){
            int pivot=j;
            while(pivot<size && !matrix[pivot][j])++pivot;
            if(pivot==size)return 0;
            if(pivot!=j){
                std::swap(matrix[pivot],matrix[j]);
                det=prime-det;
            }
            det=mod(I(det)*matrix[j][j]);
            int invpivot=reciprocal(matrix[j][j]);
            for(int i=j+1;i<size;++i){
                I multiplier=I(matrix[i][j])*invpivot%prime;
                for(int b=j+1;b<size;++b)
                    matrix[i][b]=mod(matrix[i][b]-multiplier*matrix[j][b]);
            }
        }
        return det;
    }
    void run() const {
        constexpr int rows[]={0,0,0,3,4,9,13,13};
        constexpr int counts[]={0,0,0,28,1015,8926,43363,162635};
        int total=0,above=0;
        std::cout<<"prime h cases sum-of-determinants-mod-prime\n";
        for(int h=3;h<=7;++h){
            Plan plans[2]={{h-1,0,rows[h]},{h-1,1,rows[h]}};
            std::ifstream file("data/cert"+std::to_string(h)+".tsv");
            std::string header;
            std::getline(file,header);
            assert(header=="e\tm\tq\ti\tj\tr\tk\tmask\tdet" || header=="e\tm\tq\ti\tj\tr\tk\tmask\tdet\r");
            int e,m,q,i,j,r,k,mask,residue,sum=0,num=0;
            while(file>>e>>m>>q>>i>>j>>r>>k>>mask>>residue){
                assert(e>h && e<=49 && e<m && m<=169 && std::gcd(e,m)==1);
                assert(m<q && r==e*m-e-m-q && r>=11 && r<=2346 && r==i*e+j*m);
                assert(i>=0 && j>=0 && k==(i+1)*(j+1) && k>=h);
                int det=determinant(plans[r%2],e,m,r,mask);
                assert(det!=0);
                if(prime==65537)assert(det==residue);
                sum=mod(sum+det);
                ++num;
                if(r>60)++above;
            }
            assert(file.eof() && num==counts[h]);
            std::cout<<prime<<' '<<h<<' '<<num<<' '<<sum<<std::endl;
            total+=num;
        }
        assert(total==215967 && above==214566);
        std::cout<<"Nonzero minors "<<total<<", including "<<above<<" with r > 60.\n";
        if(prime==65537)std::cout<<"All recorded determinant residues agree.\n";
    }
};
} // namespace
int main(int argc,char **argv){
    assert(argc==2);
    std::string key=argv[1];
    if(key=="65537")Verify<65537>().run();
    else if(key=="1000000007")Verify<1000000007>().run();
    else return 2;
}
