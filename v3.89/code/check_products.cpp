// GST v3.89. Check each one- or two-plane product certificate directly.
// Usage: check_products words.txt products.txt retained.txt
// The input words are certified separately. A zero means "pass to the next
// stage". This checker never infers that the search for certificates is exhaustive.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/resource.h>

namespace {
using Coeff = std::array<int,5>;
using Values = std::array<int,15>;
using Planes = std::array<Values,45>;
int line = 0;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void limit_memory() {
    rlimit bound{};
    require(getrlimit(RLIMIT_AS, &bound)==0, "getrlimit failed");
    constexpr rlim_t ceiling=27500000000ULL;
    if (bound.rlim_cur==RLIM_INFINITY || bound.rlim_cur>ceiling) {
        bound.rlim_cur=ceiling;
        require(setrlimit(RLIMIT_AS, &bound)==0, "setrlimit failed");
    }
}

// Construct coefficient vectors by choosing their supports and roles.
// Sort each family lexicographically. The first two use first nonzero positive.
// Plane identifiers are 0-9, 10-24, 25-44 in this order.
Planes build_planes() {
    std::array<std::vector<Coeff>,3> families;
    for(int i=0;i<5;++i) for(int j=0;j<5;++j) if(i!=j) {
        Coeff c{};
        if(i<j) {
            c[i]=1; c[j]=-1;
            families[0].push_back(c);
        }
        c.fill(1); c[i]=-2; c[j]=-1;
        families[2].push_back(c);
    }
    for(int zero=0;zero<5;++zero) {
        int first=(zero==0 ? 1:0);
        for(int j=first+1;j<5;++j) if(j!=zero) {
            Coeff c{};
            c.fill(-1); c[zero]=0; c[first]=c[j]=1;
            families[1].push_back(c);
        }
    }
    Planes planes{};
    int id=0;
    for(auto& group : families) {
        std::sort(group.begin(),group.end());
        require(std::adjacent_find(group.begin(),group.end())==group.end(),"duplicate plane");
        for(const Coeff& c : group) {
            Values& h=planes.at(id++);
            std::copy(c.begin(),c.end(),h.begin());
            int a=5;
            for(int i=0;i<5;++i) for(int j=i+1;j<5;++j) h[a++]=c[i]+c[j];
        }
    }
    require(id==45,"plane inventory");
    return planes;
}

struct Word {
    int size;
    std::array<int,19> label{}, sign{};
    Values hidden;
    Word(const std::string& w, const Values& weights): size(int(w.size())), hidden(weights) {
        require(!w.empty() && w.size()<=19 && w[0]=='A',"bad word length or origin");
        for(int t=0;t<size;++t) {
            const char c=w[t];
            require(('A'<=c && c<='O') || ('a'<=c && c<='o'),"bad letter");
            sign[t]=(c<='O' ? 1:-1);
            label[t]=c-(sign[t]>0 ? 'A':'a');
            --hidden[label[t]];
        }
        for(int m:hidden) require(m>=0 && m%2==0,"invalid split multiplicity");
    }
};

struct Product {
    std::array<std::vector<int>,2> ranks;
    Values cancelled{};
    int xval=1, yval=1;
};

// Traverse both arcs from x to y. Each arc includes its two visible
// endpoints. Traversing the cut changes the lift's sign (degree nine).
// A fixed root at position t gets rank 3t. For a charged open gap (a,b)
// put H at 3a+1 and G at 3b-1. This separates two unknown roots even
// when they have the same adjacent bounding observations.
void add_plane(Product& product, const Word& w, const Values& h,
               int x, int y, bool is_H) {
    int hx=h[w.label[x]], hy=h[w.label[y]];
    require(hx && hy,"invisible endpoint");
    product.xval*=std::abs(hx);
    product.yval*=std::abs(hy);
    int roots=0;
    for(int a=0;a<15;++a) if(h[a]==0) {
        product.cancelled[a]+=w.hidden[a];
        roots+=w.hidden[a];
    }
    for(int arc=0;arc<2;++arc) {
        const int step=(arc==0 ? 1:-1);
        auto& positions=product.ranks[arc];
        int previous=0, observation=hx*w.sign[x];
        for(int t=1;t<w.size;++t) {
            int raw=x+step*t;
            int z=(raw+w.size)%w.size;
            int value=h[w.label[z]]*w.sign[z];
            if(raw<0 || raw>=w.size) value=-value;
            if(value==0) {
                positions.push_back(3*t);
                ++roots;
                continue;
            }
            int invisible=t-previous-1;
            int predicted=(invisible%2 ? -observation:observation);
            if(predicted*value<0) {
                positions.push_back(is_H ? 3*previous+1:3*t-1);
                ++roots;
            }
            if(z==y) break;
            previous=t;
            observation=value;
        }
    }
    // Hidden multiplicities + one per invisible letter + charges = 9
    // is equivalent to saturation for this individual plane.
    require(roots==9,"unsaturated plane");
}

int verify(const std::string& row, const Word& w, const Planes& planes) {
    std::istringstream in(row);
    int r,x,y;
    require(bool(in>>r) && 0<=r && r<=2,"invalid product length");
    if(r==0) {
        require((in>>std::ws).eof(),"extra pass data");
        return 0;
    }
    require(bool(in>>x>>y) && x>=0 && x<w.size && y>=0 && y<w.size && x!=y,
            "invalid endpoints");
    Product H,G;
    for(int j=0;j<2*r;++j) {
        int id;
        require(bool(in>>id) && id>=0 && id<45,"invalid plane ID");
        add_plane(j<r ? H:G, w, planes[id], x, y, j<r);
    }
    require((in>>std::ws).eof(),"extra witness data");
    require(H.cancelled==G.cancelled,"hidden factors do not cancel");
    bool strict=false;
    for(int arc=0;arc<2;++arc) {
        auto& u=H.ranks[arc];
        auto& v=G.ranks[arc];
        require(u.size()==v.size(),"unequal arc counts");
        std::sort(u.begin(),u.end());
        std::sort(v.begin(),v.end());
        for(std::size_t i=0;i<u.size();++i) {
            require(u[i]>=v[i],"root order not forced");
            strict|=u[i]>v[i];
        }
    }
    // In the chart x=0,y=infinity the absolute coordinate increases
    // along each arc. The sorted comparison forces the first cross
    // product to dominate the second, strictly if any rank is strict.
    const int lhs=H.xval*G.yval, rhs=G.xval*H.yval;
    require(lhs<rhs || (lhs==rhs && strict),"no endpoint contradiction");
    return r;
}
} // namespace

int main(int argc,char** argv) {
    try {
        limit_memory();
        require(argc==4,"usage: check_products words.txt products.txt retained.txt");
        const Planes planes=build_planes();
        std::ifstream words(argv[1]), certificates(argv[2]);
        require(words && certificates,"cannot open inputs");
        std::ofstream retained(argv[3]);
        require(bool(retained),"cannot open output");
        std::string profile,w,row;
        Values weights{};
        int count=0, single_left=0, both_left=0, profiles=0, total=0;
        auto report=[&](){
            require(count>0,"empty profile block");
            std::cout<<profile<<' '<<count<<' '<<single_left<<' '<<both_left<<'\n';
        };
        while(std::getline(words,w)) {
            ++line;
            require(!w.empty(),"empty input line");
            if(w[0]=='>') {
                if(profiles) report();
                require(w.size()==16 && w.substr(1)>profile,"invalid profile or ordering");
                profile=w.substr(1);
                for(int i=0;i<15;++i) {
                    require(profile[i]>='0' && profile[i]<='3',"invalid profile digit");
                    weights[i]=profile[i]-'0';
                }
                require(std::accumulate(weights.begin(),weights.end(),0)==19,"profile degree");
                retained<<w<<'\n';
                ++profiles;
                count=single_left=both_left=0;
                continue;
            }
            require(profiles>0,"missing header");
            require(bool(std::getline(certificates,row)),"unexpected end of witness data");
            int r=verify(row,Word(w,weights),planes);
            ++count;
            ++total;
            if(r!=1) ++single_left;
            if(r==0) {
                ++both_left;
                retained<<w<<'\n';
            }
        }
        require(words.eof() && !words.bad(),"input read error");
        require(profiles==54 && total==725978,"incomplete input inventory");
        require(!std::getline(certificates,row) && certificates.eof()
                && !certificates.bad(),"extra witness lines or read error");
        report();
        retained.close();
        require(bool(retained) && bool(std::cout.flush()),"output write error");
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<"check_products at words line "<<line<<": "<<error.what()<<'\n';
        return 1;
    }
}
