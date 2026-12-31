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

int main(int argc,char**argv){
    assert(argc==3);ifstream input(argv[1]);assert(input);filesystem::path out=argv[2];filesystem::create_directories(out);
    int m;input>>m;assert(m==12);vector<Poset> posets;
    for(int k=0;k<m;++k){Poset p;int nr;input>>p.rec>>p.u>>p.v>>p.n>>nr>>p.canonical;
        for(int j=0;j<nr;++j){int a,b;input>>a>>b;assert(0<=a&&a<b&&b<p.n);p.rel.emplace_back(a,b);}
        enumerate_marks(p);posets.push_back(p);
    }
    ofstream local(out/"local_options.csv");local<<"record,upper,lower,a,b,c,e,f,cost\n";
    vector<Poset> canon;size_t local_size=0;
    for(auto&p:posets){local_size+=p.opts.size();for(auto&[t,w]:p.opts){local<<p.rec<<','<<p.u<<','<<p.v;for(int x:t)local<<','<<x;local<<','<<w<<'\n';}if(p.canonical)canon.push_back(p);}
    assert(canon.size()==9);vector<int>heights;for(auto&p:canon)heights.push_back(p.n);Capacity all(heights);assert(all.N==41);
    vector<T>N;int domain=0,matching=0,impossible=0;
    for(int a=0;a<=41;++a)for(int b=0;b<=41-a;++b)for(int c=0;c<=a;++c)
      for(int e=0;e<=41-a-b;++e)for(int f=0;f<=a-c;++f){
        if(2*b<a+e+2||2*c<42-a+f)continue;++domain;T t={a,b,c,e,f};
        if(all.count(t)){++matching;continue;}
        if(15<=a&&a<=25&&b==40-a&&c==a-1&&e==1&&f==1){++impossible;continue;}N.push_back(t);
      }
    assert(domain==12656&&matching==10683&&impossible==11&&N.size()==1962);
    vector<Scenario> scenarios;
    for(int size=1;size<=3;++size){vector<int>ids,costs;
      function<void(int)> select=[&](int first){
        if((int)ids.size()==size){
          function<void(int,int)> choose=[&](int k,int total){
            if(k==size){
              Scenario s;s.ids=ids;s.costs=costs;T sum{};
              function<void(int)> kernels=[&](int at){
                if(at==size){s.sums.insert(sum);return;}
                for(auto&[t,w]:canon[ids[at]].opts)if(w==costs[at]){
                  for(int j=0;j<5;++j)sum[j]+=t[j];kernels(at+1);for(int j=0;j<5;++j)sum[j]-=t[j];}
              };kernels(0);if(!s.sums.empty())scenarios.push_back(s);return;
            }
            for(int w=1;w<=3;++w)if(total+w<=3){costs.push_back(w);choose(k+1,total+w);costs.pop_back();}
          };choose(0,0);return;
        }
        for(int i=first;i<9;++i){ids.push_back(i);select(i+1);ids.pop_back();}
      };select(0);
    }
    assert(scenarios.size()==69);ofstream defs(out/"scenarios.csv");defs<<"id,records,costs,kernels,positive_profiles\n";
    ofstream counts(out/"low_cost_counts.bin",ios::binary);counts.write("G335C001",8);u32(counts,N.size());u16(counts,scenarios.size());u16(counts,4);
    int positive=0,kernels=0;uint64_t tests=0;
    for(size_t id=0;id<scenarios.size();++id){auto&s=scenarios[id];vector<int>rest,records;
      for(int i=0;i<9;++i)if(find(s.ids.begin(),s.ids.end(),i)==s.ids.end())rest.push_back(canon[i].n);else records.push_back(canon[i].rec);
      Capacity cap(rest);int hits=0;kernels+=s.sums.size();
      for(auto&t:N){uint64_t z=0;for(auto&u:s.sums){T r;for(int j=0;j<5;++j)r[j]=t[j]-u[j];z+=cap.count(r);}assert(z<=(uint64_t(1)<<32)-1);u32(counts,z);hits+=z>0;++tests;}
      if(hits){++positive;assert(records==vector<int>{3}&&s.costs==vector<int>{3}&&hits==1962);}
      defs<<id<<','<<joined(records)<<','<<joined(s.costs)<<','<<s.sums.size()<<','<<hits<<'\n';
    }
    assert(positive==1&&kernels==432&&tests==135378);
    cout<<"PASS "<<local_size<<" local profiles from "<<valid_mark_assignments<<" valid palette assignments; 69 scenarios; 432 kernels; 135378 exact counts; one positive scenario\n";
}
