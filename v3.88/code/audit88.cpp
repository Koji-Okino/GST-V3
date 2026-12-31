// Independent count for the three d=5 rows in GST v3.88.
// c++ -O2 -std=c++17 audit88.cpp -o audit88
// Linux, POSIX resource limits. No input files.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <vector>

namespace {
constexpr int n = 9, L = 5, S = 15, H = 45, N = 19;
using Pattern = std::array<int,S>;
using Plane = std::array<int,L>;

struct Incidence {
    Pattern mask{};
    int edge[L][L]{};
    std::array<Pattern,H> value{};

    Incidence() {
        // Write each split as a five-bit set.
        int e = L;
        for (int i=0;i<L;++i) {
            mask[i] = 1<<i;
            for (int j=i+1;j<L;++j) {
                mask[e] = (1<<i)|(1<<j);
                edge[i][j] = edge[j][i] = e++;
            }
        }
        // Choose the two labels of a diagonal, the omitted label and
        // its three matchings, then the two negative coordinates.
        std::vector<Plane> forms;
        for (int i=0;i<L;++i) {
            for (int j=0;j<L;++j) if (j!=i) {
                if (i<j) {
                    Plane a{};
                    a[i]=1; a[j]=-1;
                    forms.push_back(a);
                }
                Plane b{1,1,1,1,1};
                b[i]=-2; b[j]=-1;
                forms.push_back(b);
            }
            int pivot = (i+1)%L;
            for (int j=0;j<L;++j) if (j!=i && j!=pivot) {
                Plane c{-1,-1,-1,-1,-1};
                c[i]=0; c[j]=c[pivot]=1;
                forms.push_back(c);
            }
        }
        if (e!=S || forms.size()!=H) throw std::logic_error("dimensions");
        for (int h=0;h<H;++h) for (int j=0;j<S;++j)
            for (int i=0;i<L;++i) if (mask[j]&(1<<i))
                value[h][j] += forms[h][i];
    }
};

struct Capacity {
    int marked, flip, limit;
};

struct Gap {
    // Before the first visible visit, head is the initial gap parity.
    // After that visit, carry transports the latest sign across the gap.
    int head = 1, first = 0, carry = 0, budget = n;
};

using Gaps = std::array<Gap,H>;

struct Audit {
    const Incidence& index;
    Pattern left{};
    std::array<int,N> path{};
    std::vector<Capacity> tests;
    std::uint64_t before=0, after=0;

    Audit(const Incidence& inc,const std::string& row) : index(inc) {
        Gaps initial{};
        Pattern residual{};
        int total = 0;
        for (int j=0;j<S;++j) {
            left[j]=row.at(j)-'0';
            total += left[j];
            for (int h=0;h<H;++h) if (!index.value[h][j])
                initial[h].budget -= left[j];
        }
        if (total!=N || left[0]!=1) throw std::logic_error("profile");
        for (const auto& g : initial) if (g.budget<0) throw std::logic_error("plane");
        // Recompute every difference degree from the two memberships.
        for (int e=L;e<S;++e) {
            residual[e]=n;
            for (int j=0;j<S;++j) {
                int intersection = index.mask[j]&index.mask[e];
                if (!intersection || intersection==index.mask[e]) residual[e]-=left[j];
            }
        }
        int options = 0;
        for (int missing=0;missing<L;++missing) {
            int a=(missing+1)%L;
            for (int k=2;k<=4;++k) {
                ++options;
                int b=(missing+k)%L, c=(missing+2+k%3)%L, d=(missing+2+(k-1)%3)%L;
                // The chosen matching is ab|cd. Both other matchings must be clean.
                auto pair = [&](int i,int j) {return index.edge[i][j];};
                int ac=pair(a,c), bd=pair(b,d), ad=pair(a,d), bc=pair(b,c);
                if (residual[ac]+residual[bd]+residual[ad]+residual[bc]) continue;
                int h = left[ac]+left[bd];
                if (h!=left[ad]+left[bc]) throw std::logic_error("degrees");
                tests.push_back({(1<<pair(a,b))|(1<<pair(c,d)),
                                 (1<<ac)|(1<<bd)|(1<<ad)|(1<<bc), h/2});
            }
        }
        if (options!=15) throw std::logic_error("quartets");
        extend(0,0,1,initial);
    }

    bool capacity(int length) const {
        for (const auto& test : tests) {
            int color=0, used[2]={0,0};
            for (int t=0;t<length;++t) {
                int bit=1<<path[t];
                if (bit&test.flip) color ^= 1;
                if ((bit&test.marked) && ++used[color]>test.limit) return false;
            }
        }
        return true;
    }

    void extend(int depth,int letter,int sign,const Gaps& prev) {
        Gaps next;
        for (int h=0;h<H;++h) {
            auto& g=next[h];
            g=prev[h];
            int z=index.value[h][letter]*sign;
            if (z) {
                int observed = z>0 ? 1 : -1;
                if (!g.first) g.first=observed;
                else if (g.carry!=observed && --g.budget<0) return;
                g.carry=observed;
            } else if (g.first) g.carry=-g.carry;
            else g.head=-g.head;
        }
        path[depth]=letter;
        --left[letter];
        if (std::none_of(left.begin(),left.end(),[](int x){ return (x&1)!=0; })) {
            bool closes=true;
            for (const auto& g : next) {
                // The lift changes sign after a turn because n=9 is odd.
                if (g.first && !g.budget && g.carry*g.head!=-g.first) {
                    closes=false;
                    break;
                }
            }
            if (closes) {
                ++before;
                if (capacity(depth+1)) ++after;
            }
        }
        for (int j=0;j<S;++j) if (left[j]) {
            extend(depth+1,j,-1,next);
            extend(depth+1,j, 1,next);
        }
        ++left[letter];
    }
};
}

int main() {
    struct rlimit lim{};
    if (getrlimit(RLIMIT_AS,&lim)) throw std::runtime_error("getrlimit");
    constexpr rlim_t bound=27500000000ULL;
    if (lim.rlim_cur==RLIM_INFINITY || lim.rlim_cur>bound) {
        lim.rlim_cur=bound;
        if (setrlimit(RLIMIT_AS,&lim)) throw std::runtime_error("setrlimit");
    }
    const Incidence index;
    for (const std::string row : {"111110022022222","111110112112222","111111111122221"}) {
        Audit run(index,row);
        std::cout << row << ' ' << run.before << ' ' << run.after << std::endl;
    }
}
