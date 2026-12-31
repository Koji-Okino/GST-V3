// Emit the signed words of GST v3.88, Section 10, in search order.
// Header >profile, then A to O for positive splits, a to o for negative.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>

namespace {
int word[19],sg[19];
constexpr int degree = 9, planes = 45;
const std::array<std::string,15> split = {
    "1","2","3","4","5","12","13","14","15","23","24","25","34","35","45"
};
using Signs = std::array<int,planes>;
struct State {
    Signs first{}, last{}, room{};
};

struct Search {
    std::array<int,15> remaining{};
    std::array<Signs,15> value{};
    State initial;
    std::uint64_t count = 0, cross_ok = 0, accepted = 0;
    int q[15]{}, edge[5][5]{};
    bool cross[45]{};
    struct Rule { int trigger, test, limit; };
    Rule rules[15]{};
    int nr = 0;

    bool allowed(int length) const {
        for(int i=0;i<nr;i++){
            int color=0, seen[2]{};
            for(int j=0;j<length;j++){
                int mask=1<<word[j];
                if(mask & rules[i].trigger) color^=1;
                if((mask & rules[i].test) && ++seen[color]>rules[i].limit) return false;
            }
        }
        return true;
    }

    explicit Search(const std::string& profile) {
        for (int k=0; k<15; ++k) remaining[k]=profile.at(k)-'0';
        int index=5,sum=0;
        for(int i=0;i<5;i++) for(int j=i+1;j<5;j++) edge[j][i]=edge[i][j]=index++;
        for(int w:remaining){if(w<0||w>9)throw std::logic_error("digit"); sum+=w;}
        if(sum!=19||remaining[0]!=1||profile.size()!=15) throw std::logic_error("profile");
        int h=0;
        for (std::array<int,5> c : {std::array<int,5>{-1,0,0,0,1},
                                   {-1,-1,0,1,1}, {-2,-1,1,1,1}}) {
            do {
                // Only the first two shapes contain both orientations.
                int first=0;
                for (int x:c) if (!first) first=x;
                if (first<0 && std::count(c.begin(),c.end(),-2)==0) continue;
                initial.room.at(h)=degree;
                for (int k=0; k<15; ++k) {
                    int sum=0;
                    for (char i:split[k]) sum+=c[i-'1'];
                    value[k][h]=(sum>0)-(sum<0);
                    // Deduct the entire forced order, including unrecorded roots.
                    if (!sum) initial.room[h]-=remaining[k];
                }
                if(std::count(c.begin(),c.end(),0)==3){
                    int i=std::find(c.begin(),c.end(),1)-c.begin();
                    int j=std::find(c.begin(),c.end(),-1)-c.begin();
                    q[edge[i][j]]=initial.room[h];
                    cross[h]=profile.substr(0,6)=="110001" && (i<2)!=(j<2);
                }
                if (initial.room[h++]<0) throw std::logic_error("negative residual degree");
            } while (std::next_permutation(c.begin(),c.end()));
        }
        if (h!=planes) throw std::logic_error("plane count");
        // The least label i is paired with j in the target matching.
        for(int i=0;i<5;i++) for(int j=i+1;j<5;j++)
        for(int k=i+1;k<5;k++) if(k!=j) for(int l=k+1;l<5;l++) if(l!=j){
            int a=edge[i][k], b=edge[j][l], c=edge[i][l], d=edge[j][k];
            if(q[a]+q[b]+q[c]+q[d]) continue;
            int M=remaining[a]+remaining[b];
            if(M!=remaining[c]+remaining[d])throw std::logic_error("degrees");
            rules[nr++]={(1<<a)|(1<<b)|(1<<c)|(1<<d),
                         (1<<edge[i][j])|(1<<edge[k][l]),M/2};
        }
    }

    // Multiply every observation at position t (from zero) by (-1)^t.
    // The b invisible visits between successive observations give a position
    // difference b+1. Thus equality of transformed signs costs one unit.
    void visit(int t, const State& state) {
        // Closing is possible exactly when all unspent multiplicities are even.
        // Further visits can still occur, so the search continues after a close.
        if (t && std::all_of(remaining.begin(),remaining.end(),[](int x){return x%2==0;})) {
            bool ok=true, no_cross=true;
            for (int h=0; h<planes; ++h) {
                // Repeating the first observation after t events adds the
                // position factor (-1)^t and the homogeneous factor (-1)^degree.
                int back=(t+degree)%2 ? -state.first[h] : state.first[h];
                int close=(back && back==state.last[h]);
                if(close>state.room[h]) ok=false;
                if(cross[h] && (close || state.room[h]!=initial.room[h])) no_cross=false;
            }
            if(ok){
                ++count;
                if(no_cross){
                    ++cross_ok;
                    if(allowed(t)) {
                        ++accepted;
                        for(int k=0;k<t;k++) std::cout << char(65+word[k]+(sg[k]<0?32:0));
                        std::cout<<'\n';
                    }
                }
            }
        }
        // Root the word at positive singleton 1. Retain all later signs,
        // both directions of traversal and any remaining label symmetries.
        for (int k=0; k<(t ? 15 : 1); ++k) if (remaining[k]) {
            --remaining[k];
            for (int s=1; s>=(t ? -1 : 1); s-=2) {
                State next=state;
                bool ok=true;
                for (int h=0; h<planes; ++h) if (value[k][h]) {
                    int sig=(t%2 ? -s : s)*value[k][h];
                    if (!next.first[h]) next.first[h]=sig;
                    if (next.last[h]==sig && --next.room[h]<0) {
                        ok=false;
                        break;
                    }
                    next.last[h]=sig;
                }
                word[t]=k;sg[t]=s;if (ok) visit(t+1,next);
            }
            ++remaining[k];
        }
    }
};
}

int main() {
    rlimit r{};
    if (getrlimit(RLIMIT_AS,&r)) throw std::runtime_error("getrlimit");
    constexpr rlim_t ceiling=27500000000ULL;
    if (r.rlim_cur==RLIM_INFINITY || r.rlim_cur>ceiling) {
        r.rlim_cur=ceiling;
        if (setrlimit(RLIMIT_AS,&r)) throw std::runtime_error("setrlimit");
    }
    std::string p; while(std::cin>>p) {
        std::cout<<">"<<p<<"\n"; Search search(p);
        search.visit(0,search.initial);
        std::cerr<<p<<' '<<search.count<<' '<<search.cross_ok<<' '<<search.accepted<<std::endl;
    }
}
