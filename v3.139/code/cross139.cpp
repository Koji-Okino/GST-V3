// GST v3.139. Optional C++17 check of (45)-(50). Run from the archive root.
// Only the standard library is used. The two JSON files are read, never changed.
//
// F139.json is taken as input. This does not rederive F from the 55 rows,
// check the coprimality test in (47), or test any characteristic-zero claim.
// The minor calculation shares the mathematics of (50) with minors139.py.
// It uses other nodes, a different projective substitution algorithm, a
// decimation-in-frequency transform and explicit division in the prime field.
// The stored minor coefficients are read only after inversion of the transform.

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using F = std::uint32_t;
using Wide = std::uint64_t;
using Vec = std::vector<F>;
using Table = std::vector<Vec>;
constexpr F P = 998244353;
constexpr int N = 1 << 17, M = 326, L = 322, E = 212;
constexpr int bound = (L-E)*L + (M-E)*M;
static_assert(bound == 72584 && bound < N);
static_assert(2*Wide(P)*P + P < (Wide(1) << 61));

void check(bool ok, const char *what) {
    if (!ok) throw std::runtime_error(what);
}
F add(F a, F b) { return a+b >= P ? a+b-P : a+b; }
F sub(F a, F b) { return a < b ? a+P-b : a-b; }
F mul(F a, F b) { return F(Wide(a)*b % P); }
F power(F a, F n) {
    F b = 1;
    for (; n; n >>= 1, a = mul(a,a)) if (n & 1) b = mul(a,b);
    return b;
}
F inv(F a) {
    check(a != 0, "zero divisor");
    return power(a, P-2);
}

// Strict dimensions, separators, nonnegative canonical residues and EOF.
Table read_table(const char *path, int rows, int cols) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(std::string("cannot open ") + path);
    auto take = [&](char want) {
        char got = 0;
        check((in >> got) && got == want, "unexpected table syntax");
    };
    Table tab(rows, Vec(cols));
    take('[');
    for (int i=0; i<rows; ++i) {
        if (i) take(',');
        take('[');
        for (int j=0; j<cols; ++j) {
            if (j) take(',');
            std::int64_t v;
            check((in >> v) && v>=0 && v<P, "bad residue");
            tab[i][j] = F(v);
        }
        take(']');
    }
    take(']');
    in >> std::ws;
    check(in.eof(), "trailing data");
    return tab;
}

// Horner translation by 2, then reversal, respecting the supplied degree
// even when the last coefficient vanishes. Each step incorporates one more
// coefficient in the Horner recursion for p(2+t). Reversal gives t^d p(2+1/t).
void change(Vec &p) {
    int d = int(p.size())-1;
    for (int k=d-1; k>=0; --k)
        for (int j=k; j<d; ++j)
            p[j] = add(p[j], add(p[j+1],p[j+1]));
    std::reverse(p.begin(), p.end());
}
Table project(Table t) {
    for (auto &row : t) change(row);
    Vec col(L+1);
    for (int j=0; j<=M; ++j) {
        for (int i=0; i<=L; ++i) col[i] = t[i][j];
        change(col);
        for (int i=0; i<=L; ++i) t[i][j] = col[i];
    }
    return t;
}

struct Transform {
    Vec root;
    Transform() : root(N) {
        check((P-1)%N == 0, "transform length");
        const F theta = power(3,(P-1)/N);
        check(power(theta,N)==1 && power(theta,N/2)==P-1, "root order");
        // H = {theta^k} is the set of Nth roots of unity. At every node
        // of the Python calculation (3H), the Nth power equals 3^N.
        check(power(3,N)!=1, "overlapping cosets");
        root[0]=1;
        for (int k=1; k<N; ++k) root[k]=mul(root[k-1],theta);
    }
    // Natural input, bit-reversed output. No bit permutation between the
    // two transforms is needed, as the node computations are pointwise.
    void forward(Vec &a) const {
        for (int half=N/2; half; half/=2) {
            int step=N/(2*half);
            for (int s=0; s<N; s+=2*half)
                for (int j=0; j<half; ++j) {
                    F x=a[s+j], y=a[s+j+half];
                    a[s+j]=add(x,y);
                    a[s+j+half]=mul(sub(x,y), root[j*step]);
                }
        }
    }
    // Reverse each butterfly with inverse twiddles and normalize once.
    void inverse(Vec &a) const {
        for (int half=1; half<N; half*=2) {
            int step=N/(2*half);
            for (int s=0; s<N; s+=2*half)
                for (int j=0; j<half; ++j) {
                    F x=a[s+j], y=mul(a[s+j+half],root[(N-j*step)%N]);
                    a[s+j]=add(x,y);
                    a[s+j+half]=sub(x,y);
                }
        }
        F scale=inv(N);
        for (F &x : a) x=mul(x,scale);
    }
    F node(int i) const {
        int k=0;
        for (int b=1; b<N; b*=2) { k=2*k+(i&1); i>>=1; }
        return root[k];
    }
};

using Poly = std::array<F,M+1>;
struct Node { Poly a{},b{}; };

// For each fixed z coefficient, transform its w coefficients, first in A,
// then in B. Here t[i][j] multiplies w^i z^j in A and z^i w^j in B.
std::vector<Node> samples(const Table &t, const Transform &tr) {
    std::vector<Node> out(N);
    Vec v(N);
    for (int j=0; j<=M; ++j) {
        std::fill(v.begin(),v.end(),0);
        for (int i=0; i<=L; ++i) v[i]=t[i][j];
        tr.forward(v);
        for (int k=0; k<N; ++k) out[k].a[j]=v[k];
    }
    for (int i=0; i<=L; ++i) {
        std::fill(v.begin(),v.end(),0);
        std::copy(t[i].begin(),t[i].end(),v.begin());
        tr.forward(v);
        for (int k=0; k<N; ++k) out[k].b[i]=v[k];
    }
    return out;
}

template<class Row> F at(const Row &r, F x) {
    F y=0;
    for (auto i=r.rbegin(); i!=r.rend(); ++i) y=add(mul(x,y),*i);
    return y;
}
F original(const Table &f, F u, F v) {
    F y=0;
    for (auto i=f.rbegin(); i!=f.rend(); ++i) y=add(mul(u,y),at(*i,v));
    return y;
}

// Check both argument orders against the definition, without translating
// the input grid or using an FFT to compute the expected values.
void spot_checks(const Table &f, const Transform &tr, const std::vector<Node> &s) {
    for (int k : {0,1,29,12345,N-1}) {
        const F w=tr.node(k), u=add(2,inv(w));
        for (F z : {1u,7u,321u}) {
            F v=add(2,inv(z));
            F a=mul(mul(power(w,L),power(z,M)),original(f,u,v));
            F b=mul(mul(power(w,M),power(z,L)),original(f,v,u));
            check(at(s[k].a,z)==a && at(s[k].b,z)==b, "projective evaluation");
        }
    }
}

// Replace a by a mod b in the live range [0,n-1]. For adjacent degrees,
// compute the linear quotient explicitly and subtract both terms in a
// single pass. Adding 2P^2 prevents unsigned underflow and fits in 61 bits.
void remainder(Poly &a, const Poly &b, int m, int n) {
    const F reciprocal=inv(b[n]);
    if (m==n+1) {
        F q1=mul(a[m],reciprocal);
        F q0=mul(sub(a[n],mul(q1,b[n-1])),reciprocal);
        a[0]=sub(a[0],mul(q0,b[0]));
        for (int i=1; i<n; ++i)
            a[i]=F((2*Wide(P)*P + a[i] - Wide(q0)*b[i] - Wide(q1)*b[i-1]) % P);
    } else {
        for (int shift=m-n; shift>=0; --shift) {
            F q=mul(a[n+shift],reciprocal);
            for (int i=0; i<n; ++i) a[shift+i]=sub(a[shift+i],mul(q,b[i]));
        }
    }
}

// Equation (50), including the sign of the block exchange. At each shift
// verify the degree needed by the next use of the recurrence. A degree
// drop terminates the check instead of assuming a generic remainder chain.
std::pair<F,F> minors(Node &s) {
    Poly *a=&s.a, *b=&s.b;
    int m=M, n=L;
    check((*a)[M]!=0 && (*b)[L]!=0, "initial degrees");
    F scale=1;
    while (n>E) {
        if (((m-E)*(n-E))%2) scale=sub(0,scale);
        scale=mul(scale,power((*b)[n],m-n+1));
        remainder(*a,*b,m,n);
        check((*a)[n-1]!=0, "exceptional degree drop");
        std::swap(a,b);
        m=n;
        --n;
    }
    scale=mul(scale,power((*b)[E],m-E-1));
    return {mul(scale,(*b)[0]),mul(scale,(*b)[E])};
}
} // namespace

int main() try {
    const auto raw=read_table("data/F139.json",L+1,M+1);
    Transform tr;
    std::cout << "Prime " << P << ", subgroup order " << N
              << ", 3^N mod P = " << power(3,N) << ". Disjoint nodes verified." << std::endl;
    auto s=samples(project(raw),tr);
    spot_checks(raw,tr,s);
    std::cout << "Both projective evaluations agree at 15 sample pairs." << std::endl;
    Vec a(N), b(N);
    for (int k=0; k<N; ++k) {
        auto pair=minors(s[k]);
        a[k]=pair.first;
        b[k]=pair.second;
    }
    std::cout << "Verified remainder degrees 326, 322, 321, ..., 212 at all "
              << N << " nodes." << std::endl;
    tr.inverse(a);
    tr.inverse(b);
    for (int i=bound+1; i<N; ++i) check(a[i]==0 && b[i]==0,"nonzero tail");
    check(a[bound]!=0 && b[bound]!=0, "minor degrees");
    const auto target=read_table("data/minors139.json",2,bound+1);
    for (int i=0; i<=bound; ++i)
        check(a[i]==target[0][i] && b[i]==target[1][i], "coefficient mismatch");
    std::cout << "Degrees " << bound << " and " << bound << ". Leading residues "
              << a[bound] << " and " << b[bound] << ". Both tails vanish.\n";
    std::cout << "All " << 2*(bound+1) << " minor coefficients agree.\n";
    return 0;
} catch (const std::exception &e) {
    std::cerr << "cross139 failed: " << e.what() << '\n';
    return 1;
}
