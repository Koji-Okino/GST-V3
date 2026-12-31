// Supplement to GST v3.87. Build with c++ -O2 -std=c++17 cpp87.cpp -o check87.
// Counts the rooted signed orders of GST v3.86 (10)-(12) for the six profiles
// in its Section 9. The program uses no input files or stored counts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>

namespace {
constexpr int degree = 8, planes = 45;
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
    std::uint64_t count = 0;

    explicit Search(const std::string& profile) {
        for (int k=0; k<15; ++k) remaining[k]=profile.at(k)-'0';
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
                if (initial.room[h++]<0) throw std::logic_error("negative residual degree");
            } while (std::next_permutation(c.begin(),c.end()));
        }
        if (h!=planes) throw std::logic_error("plane count");
    }

    // Multiply every observation at position t (from zero) by (-1)^t.
    // The b invisible visits between successive observations give a position
    // difference b+1. Thus equality of transformed signs costs one unit.
    void visit(int t, const State& state) {
        // Closing is possible exactly when all unspent multiplicities are even.
        // Further visits can still occur, so the search continues after a close.
        if (t && std::all_of(remaining.begin(),remaining.end(),[](int x){return x%2==0;})) {
            bool ok=true;
            for (int h=0; h<planes; ++h) {
                // Repeating the first observation after t events adds the
                // position factor (-1)^t and the homogeneous factor (-1)^degree.
                int back=(t+degree)%2 ? -state.first[h] : state.first[h];
                if (back && back==state.last[h] && !state.room[h]) ok=false;
            }
            if (ok) ++count;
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
                if (ok) visit(t+1,next);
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
    for (const auto* p:{"100002222011222","100002222012122","100002222111122",
                        "111000112112222","111001111112222","111001112112122"}) {
        Search search(p);
        search.visit(0,search.initial);
        std::cout<<p<<' '<<search.count<<'\n';
    }
}
