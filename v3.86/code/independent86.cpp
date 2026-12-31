// Independent integer enumeration for GST v3.86.
// Build with c++ -O2 -std=c++17 independent86.cpp -o independent86
// Output columns: n, profile, rooted signed words, words after further tests.
// This program does not read any tables, logs or other source files.

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <utility>
#include <vector>

namespace {
using Mask = std::uint64_t;
using Labels = std::array<int, 5>;
using Profile = std::array<int, 15>;
using Counts = std::pair<std::uint64_t, std::uint64_t>;
constexpr int plane_count = 45;
constexpr Mask all = (Mask{1} << plane_count) - 1;

void memory_limit() {
    rlimit r{};
    if (getrlimit(RLIMIT_AS, &r) != 0) throw std::runtime_error("getrlimit");
    const rlim_t ceiling = 27500000000ULL;
    if (r.rlim_cur == RLIM_INFINITY || r.rlim_cur > ceiling) {
        r.rlim_cur = ceiling;
        if (setrlimit(RLIMIT_AS, &r) != 0) throw std::runtime_error("setrlimit");
    }
}

std::string digits(const Profile& v) {
    std::string s;
    for (int x : v) {
        if (x < 0 || x > 9) throw std::runtime_error("invalid digit");
        s += char('0' + x);
    }
    return s;
}

// Split indices are 1,2,3,4,5,12,13,14,15,23,24,25,34,35,45,
// stored internally as 0 through 14. Coefficients sum to zero, so evaluation
// on a split is just the sum of the coefficients indexed by that split.
struct Geometry {
    int edge[5][5]{};
    Mask visible[15]{}, positive[15]{};
    Mask cross = 0;
    int size = 0;

    void add(const Labels& c) {
        const Mask bit = Mask{1} << size++;
        auto mark = [&](int s, int value) {
            if (value != 0) visible[s] |= bit;
            if (value > 0) positive[s] |= bit;
        };
        for (int i = 0; i < 5; ++i) {
            mark(i, c[i]);
            for (int j = i+1; j < 5; ++j) mark(edge[i][j], c[i]+c[j]);
        }
    }

    Geometry() {
        int s = 5;
        for (int i = 0; i < 5; ++i)
            for (int j = i+1; j < 5; ++j) edge[i][j] = edge[j][i] = s++;
        // Ten diagonals. Record those crossing the partition 12 | 345.
        for (int i = 0; i < 5; ++i) for (int j = i+1; j < 5; ++j) {
            Labels c{};
            c[i] = 1;
            c[j] = -1;
            if (i < 2 && j >= 2) cross |= Mask{1} << size;
            add(c);
        }
        // Fifteen balanced planes, choosing only one of each opposite pair.
        Labels c{-1,-1,0,1,1};
        do {
            if ((c[0] == 0 ? c[1] : c[0]) > 0)
                add(c);
        } while (std::next_permutation(c.begin(), c.end()));
        // Twenty planes spanned by exactly three split points.
        c = {-2,-1,1,1,1};
        do { add(c); } while (std::next_permutation(c.begin(), c.end()));
        if (size != plane_count) throw std::runtime_error("plane count");
    }

    int residual(int n, const Profile& m, int j) const {
        for (int s = 0; s < 15; ++s)
            if (!(visible[s] & (Mask{1} << j))) n -= m[s];
        return n;
    }
};

struct Profiles {
    const Geometry& geo;
    int n;
    Profile v{};
    std::vector<Profile> symmetries;
    std::set<Profile> representatives;

    Profiles(const Geometry& g, int degree) : geo(g), n(degree) {}

    // Exhaust nonnegative edge allocations. Entries not yet assigned are zero,
    // so exceeding any diagonal bound already rules out every extension.
    void allocate(int s, int left) {
        for (int j = 0; j < 10; ++j) if (geo.residual(n,v,j) < 0) return;
        if (s < 15) {
            for (int x = (s == 14 ? left : 0); x <= left; ++x) {
                v[s] = x;
                allocate(s+1, left-x);
            }
            v[s] = 0;
            return;
        }
        for (int j = 10; j < plane_count; ++j) if (geo.residual(n,v,j) < 0) return;
        Profile smallest = v;
        for (const auto& p : symmetries) {
            Profile u{};
            for (int i = 0; i < 15; ++i) u[i] = v[p[i]];
            smallest = std::min(smallest,u);
        }
        representatives.insert(smallest);
    }

    void singletons(const Labels& a) {
        std::copy(a.begin(), a.end(), v.begin());
        symmetries.clear();
        Labels p{0,1,2,3,4};
        do {
            bool fixes = true;
            for (int i = 0; i < 5; ++i) if (a[i] != a[p[i]]) fixes = false;
            if (!fixes) continue;
            Profile action{};
            for (int i = 0; i < 5; ++i) {
                action[i] = p[i];
                for (int j = i+1; j < 5; ++j)
                    action[geo.edge[i][j]] = geo.edge[p[i]][p[j]];
            }
            symmetries.push_back(action);
        } while (std::next_permutation(p.begin(), p.end()));
        allocate(5, 2*n+1-std::accumulate(a.begin(), a.end(), 0));
    }
};

// Each bit position tracks a different plane. Four binary digits suffice
// for every remaining allowance (0 through 8). Subtracting one on selected
// planes is simultaneous, with a separate borrow at each bit position.
struct State {
    Mask seen = 0, next = 0, first = 0, spent = 0;
    std::array<Mask,4> budget{};

    bool charge(Mask changes) {
        spent |= changes;
        for (auto& digit : budget) {
            const Mask borrow = changes & ~digit;
            digit ^= changes;
            changes = borrow;
        }
        return changes == 0;
    }
};

struct Words {
    const Geometry& geo;
    const Profile& m;
    Profile remaining{};
    std::array<int,17> word{};
    State start;
    Counts result{};
    Mask twist, forbidden = 0;
    bool permitted = true, alternate = false;

    Words(const Geometry& g, int n, const Profile& weights)
        : geo(g), m(weights), twist(n%2 ? all : 0) {
        const int k = std::accumulate(m.begin(),m.begin()+5,0)-1;
        if (k == 0) {
            for (int i = 1; i < 5; ++i)
                if (m[geo.edge[0][i]] == 1) permitted = false;
        }
        if (k == 1 && m[5] == 0) permitted = false;
        if (k == 1 && m[5] == 1) forbidden = geo.cross;
        alternate = (n == 7 && digits(m) == "110001112222011");
        for (int j = 0; j < plane_count; ++j) {
            int r = geo.residual(n,m,j);
            const Mask bit = Mask{1} << j;
            if ((forbidden & bit) && r%2) permitted = false;
            for (int b = 0; b < 4; ++b) if ((r >> b) & 1) start.budget[b] |= bit;
        }
    }

    bool alternates(int length) const {
        // The four prescribed weights here are all one. The two letters
        // are A = 13 or 45, B = 14 or 35. Other positions do not intervene.
        int first = -1, last = -1, count = 0;
        for (int i = 0; i < length; ++i) {
            int a = word[i], letter;
            if (a == 6 || a == 14) letter = 0;
            else if (a == 7 || a == 13) letter = 1;
            else continue;
            if (letter == last) return false;
            if (first == -1) first = letter;
            last = letter;
            ++count;
        }
        return count == 4 && first != last;
    }

    void order(int t, int length, State state) {
        if (t == length) {
            // On wrapping, the homogeneous lift changes sign for odd n.
            if (!state.charge(state.seen & (state.next ^ state.first ^ twist))) return;
            ++result.first;
            if (permitted && !(state.spent & forbidden) && (!alternate || alternates(t)))
                ++result.second;
            return;
        }
        for (int i = 0; i < 15; ++i) if (remaining[i]) {
            --remaining[i];
            word[t] = i;
            const Mask obs = geo.visible[i];
            for (int sign = 0; sign <= (t != 0); ++sign) {
                State s = state;
                const Mask value = geo.positive[i] ^ (sign ? obs : 0);
                if (!s.charge(obs & state.seen & (value ^ state.next))) continue;
                // Before the first observation, every token was on the plane.
                // Transport its first observed sign back over those t zeros.
                s.first |= obs & ~state.seen & (value ^ (t%2 ? all : 0));
                // Each incident token is an odd zero, hence flips the next
                // predicted sign. A visible observation resets the prediction.
                s.next = value | (state.seen & ~obs & ~state.next);
                s.seen |= obs;
                order(t+1,length,s);
            }
            ++remaining[i];
            if (t == 0) break;  // smallest present index, positive sign
        }
    }

    // At split i the number of odd real contacts has the parity of m_i.
    // Even weights can give two or more real contacts, or none.
    void multiplicities(int i = 0, int total = 0) {
        if (i == 15) {
            order(0,total,start);
            return;
        }
        for (int r = m[i]%2; r <= m[i]; r += 2) {
            remaining[i] = r;
            multiplicities(i+1,total+r);
        }
    }
};
} // namespace

int main() {
    memory_limit();
    const Geometry geometry;
    for (const int n : {7,8}) {
        Profiles p(geometry,n);
        p.singletons({1,0,0,0,0});
        p.singletons({2,0,0,0,0});
        p.singletons({1,1,0,0,0});
        if (n == 8) {
            p.singletons({3,0,0,0,0});
            p.singletons({2,1,0,0,0});
            p.singletons({1,1,1,0,0});
        }
        for (const auto& m : p.representatives) {
            Words words(geometry,n,m);
            words.multiplicities();
            std::cout << n << ' ' << digits(m) << ' ' << words.result.first
                      << ' ' << words.result.second << '\n';
        }
    }
}
