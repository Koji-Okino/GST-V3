// Separate exact enumeration of palette marks and labeled capacity assignments.
// This program does not read Python predicates, classification tables or kernels.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <sys/resource.h>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
using T=array<int,5>;
struct Poset {int rec,u,v,n,canonical;vector<pair<int,int>> rel;map<T,int> opts;};
const array<pair<int,int>,8> palette={{{0,3},{1,4},{0,5},{2,6},{4,0},{5,1},{6,0},{6,2}}};
uint64_t valid_mark_assignments=0;

void enumerate_marks(Poset &p){
    vector<int> chosen(p.n);
    function<void(int)> walk=[&](int k){
        if(k==p.n){
            ++valid_mark_assignments;T t{};int inversions=0;
            for(int i=0;i<p.n;++i){int m=chosen[i];t[0]+=m<4;t[1]+=m==5;t[2]+=m==1;t[3]+=m==6;t[4]+=m==2;
                for(int j=0;j<i;++j){auto a=palette[m],b=palette[chosen[j]];inversions+=(a.first-b.first)*(a.second-b.second)<0;}}
            auto [it,inserted]=p.opts.emplace(t,inversions);assert(inserted||it->second==inversions);return;
        }
        for(int m=0;m<8;++m){bool ok=true;
            for(auto [i,j]:p.rel)if(j==k){auto a=palette[chosen[i]],b=palette[m];if(a.first>b.first||a.second>b.second){ok=false;break;}}
            if(ok){chosen[k]=m;walk(k+1);}
        }
    };walk(0);
}

struct Capacity {
    int N,W;vector<uint64_t> prefix;
    size_t at(int a,int c,int b)const{return (size_t(a)*W+c)*W+b;}
    Capacity(const vector<int>&heights):N(0){
        for(int h:heights)N+=h;W=N+2;prefix.assign(size_t(N+1)*W*W,0);
        array<int,4> bins{};uint64_t leaves=0;
        function<void(int)> put=[&](int k){
            if(k==(int)heights.size()){++prefix[at(bins[0]+bins[1],bins[0]+1,bins[2]+1)];++leaves;return;}
            for(int color=0;color<4;++color){bins[color]+=heights[k];put(k+1);bins[color]-=heights[k];}
        };put(0);assert(leaves==(uint64_t(1)<<(2*heights.size())));
        for(int a=0;a<=N;++a)for(int c=1;c<W;++c)for(int b=1;b<W;++b)
            prefix[at(a,c,b)]+=prefix[at(a,c-1,b)]+prefix[at(a,c,b-1)]-prefix[at(a,c-1,b-1)];
    }
    uint64_t count(const T&t)const{
        int a=t[0],b=t[1],c=t[2],e=t[3],f=t[4];
        if(*min_element(t.begin(),t.end())<0||a>N||c+f>a||b+e>N-a)return 0;
        int x=a-f+1,y=N-a-e+1;
        return prefix[at(a,x,y)]+prefix[at(a,c,b)]-prefix[at(a,c,y)]-prefix[at(a,x,b)];
    }
};
void u16(ofstream&f,uint16_t x){for(int i=0;i<2;++i)f.put(char(x>>(8*i)));}
void u32(ofstream&f,uint32_t x){for(int i=0;i<4;++i)f.put(char(x>>(8*i)));}
string joined(const vector<int>&v){ostringstream s;for(size_t i=0;i<v.size();++i){if(i)s<<';';s<<v[i];}return s.str();}
struct Scenario {vector<int> ids,costs;set<T>sums;};

int encode(const T&t){int x=0;for(int y:t){assert(0<=y&&y<42);x=x*42+y;}return x;}
int main(int argc,char**argv){
    assert(argc==3);rlimit lim{27500000000ULL,27500000000ULL};assert(setrlimit(RLIMIT_AS,&lim)==0);
    ifstream input(argv[1]);assert(input);filesystem::path out=argv[2];filesystem::create_directories(out);
    int n;input>>n;assert(n==12);vector<Poset> posets,canon;
    ofstream local(out/"local_options.csv");local<<"record,upper,lower,a,b,c,e,f,cost\n";
    size_t local_rows=0;
    for(int i=0;i<n;++i){Poset p;int nr;input>>p.rec>>p.u>>p.v>>p.n>>nr>>p.canonical;
        for(int j=0;j<nr;++j){int a,b;input>>a>>b;assert(0<=a&&a<b&&b<p.n);p.rel.emplace_back(a,b);}
        enumerate_marks(p);local_rows+=p.opts.size();
        for(auto&[t,w]:p.opts){local<<p.rec<<','<<p.u<<','<<p.v;for(int x:t)local<<','<<x;local<<','<<w<<'\n';}
        posets.push_back(p);if(p.canonical)canon.push_back(p);
    }
    assert(canon.size()==9&&local_rows==1226&&valid_mark_assignments==25424);
    // Every possible changed record except matched record 3. Zero-edge records never change.
    vector<int> eligible;
    for(int i=0;i<9;++i)if(canon[i].rec!=3&&any_of(canon[i].opts.begin(),canon[i].opts.end(),[](const auto&x){return x.second>0;}))eligible.push_back(i);
    assert(eligible==vector<int>({0,2,3,5,7}));
    vector<Scenario> scenarios;
    for(int size=1;size<=5;++size){vector<int>ids,costs;
        function<void(int)> select=[&](int at){
            if((int)ids.size()==size){
                function<void(int,int)> choose=[&](int k,int total){
                    if(k==size){Scenario s;s.ids=ids;s.costs=costs;T sum{};
                        function<void(int)> build=[&](int j){
                            if(j==size){s.sums.insert(sum);return;}
                            for(auto&[t,w]:canon[ids[j]].opts)if(w==costs[j]){
                                for(int x=0;x<5;++x)sum[x]+=t[x];build(j+1);for(int x=0;x<5;++x)sum[x]-=t[x];}
                        };build(0);if(!s.sums.empty())scenarios.push_back(s);return;
                    }
                    for(int w=1;w<=5-total;++w){costs.push_back(w);choose(k+1,total+w);costs.pop_back();}
                };choose(0,0);return;
            }
            for(int j=at;j<(int)eligible.size();++j){ids.push_back(eligible[j]);select(j+1);ids.pop_back();}
        };select(0);
    }
    T special={21,14,14,5,7};ofstream spec(out/"special_scenarios.csv");spec<<"id,records,costs,kernels,count\n";
    int kernels=0,positive=0;
    for(size_t id=0;id<scenarios.size();++id){auto&s=scenarios[id];vector<int>rest,recs;
        for(int i=0;i<9;++i)if(find(s.ids.begin(),s.ids.end(),i)==s.ids.end())rest.push_back(canon[i].n);else recs.push_back(canon[i].rec);
        Capacity cap(rest);uint64_t count=0;
        for(auto&u:s.sums){T residual;for(int j=0;j<5;++j)residual[j]=special[j]-u[j];count+=cap.count(residual);}
        kernels+=s.sums.size();if(count){++positive;assert(recs.size()==1&&(recs[0]==7||recs[0]==17)&&s.costs==vector<int>{5}&&count==12);}
        spec<<id<<','<<joined(recs)<<','<<joined(s.costs)<<','<<s.sums.size()<<','<<count<<'\n';
    }
    assert(scenarios.size()==145&&kernels==1807&&positive==2);
    const int SZ=42*42*42*42*42;
    vector<uint8_t>d(SZ,255),e(SZ,255);vector<uint32_t>m(SZ),q(SZ);vector<int>active{0};d[0]=0;m[0]=1;
    vector<int>order={15,7,17,2,12,3,14,16,18},stages;int height=0;
    for(int rec:order){const auto&p=*find_if(canon.begin(),canon.end(),[&](const Poset&p){return p.rec==rec;});height+=p.n;assert(height<=41);
        vector<pair<int,int>> options;
        for(auto&[t,w]:p.opts)if(rec!=3||w==0){assert(t[2]+t[4]<=t[0]&&t[1]+t[3]<=p.n-t[0]);options.emplace_back(encode(t),w);}
        int sh=rec==2?1:rec==7?2:rec==12?4:rec==15?8:rec==17?16:0;vector<int>next;
        for(int id:active)for(auto[delta,w]:options){int j=id+delta;assert(j<SZ);int value=int(d[id])+w;assert(value<255);
            assert(!w||sh);uint32_t support=w?m[id]<<sh:m[id];
            if(value<e[j]){if(e[j]==255)next.push_back(j);e[j]=value;q[j]=support;}else if(value==e[j])q[j]|=support;
        }
        for(int id:active){d[id]=255;m[id]=0;}
        d.swap(e);m.swap(q);active.swap(next);stages.push_back(active.size());
    }
    assert(height==41&&active.size()==1318424);
    ofstream cls(out/"classification.csv");cls<<"a,b,c,e,f,minimum_local_rewrites,optimal_support_family_mask\n";
    int profiles=0;
    const uint32_t allowed=(1u<<0)|(1u<<2)|(1u<<16)|(1u<<18);
    for(int a=0;a<=41;++a)for(int b=0;b<=41-a;++b)for(int c=0;c<=a;++c)
      for(int e0=0;e0<=41-a-b;++e0)for(int f=0;f<=a-c;++f){
        if(2*b<a+e0+2||2*c<42-a+f)continue;T t={a,b,c,e0,f};int id=encode(t);++profiles;
        assert((m[id]&~allowed)==0);int family=int(bool(m[id]&1)) + 2*int(bool(m[id]&(1u<<2))) + 4*int(bool(m[id]&(1u<<16))) + 8*int(bool(m[id]&(1u<<18)));
        for(int x:t)cls<<x<<',';cls<<(d[id]==255?-1:int(d[id]))<<','<<family<<'\n';
    }
    assert(profiles==12656);
    ofstream summary(out/"dp_stages.csv");summary<<"record,reachable_states\n";for(size_t i=0;i<order.size();++i)summary<<order[i]<<','<<stages[i]<<'\n';
    cout<<"PASS 1226 local profiles from 25424 palette assignments; 145 special scenarios; 1807 kernels; 12656 exact costs and support families; 1318424 reachable final states\n";
}

