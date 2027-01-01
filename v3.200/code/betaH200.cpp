// GST v3.200 third basis check. Uses v3.199 (37), (38), (53), with
// beta = H on the shifted roots. Both original tests use the same
// moment identities. The change of basis and enumeration here differ.
// Compile as C++17 with assertions. Pipe standard output to SHA-256.
// Diagnostics go to standard error. The transcript uses LF endings.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using Z = std::int64_t;
using Row = std::array<Z,26>;
constexpr int N = 4096;

template<Z p>
struct Moments {
    Z inv[N]{}, fact[N]{}, ifact[N]{}, w[25][N]{};
    Moments() {
        fact[0] = ifact[0] = 1;
        // Obtain each inverse by Fermat, independently of earlier entries.
        for (int n=1; n<N; ++n) {
            Z x=n, y=1;
            for (Z e=p-2; e; e/=2) {
                if (e%2) y=y*x%p;
                x=x*x%p;
            }
            assert(y*n%p==1);
            inv[n]=y;
            fact[n]=fact[n-1]*n%p;
            ifact[n]=ifact[n-1]*y%p;
        }
        for (int H=13; H<=24; ++H) {
            Z power=1;
            for (int m=0; m<N; ++m) {
                if (m && m%2==0) power=power*(H-1)%p;
                w[H][m]=fact[m]*power%p*ifact[m/2]%p;
            }
        }
    }

    Row run(int H, int M, int q, int cap) const {
        int r=H*M-H-M-q;
        assert(H>=13 && H<=24 && M>=13 && M<=264 && q>std::max(H,M));
        assert(r<N && r>=cap+2 && 1<=cap && cap<=11);
        Row a{}, b{}, s{}, leading{}, answer{};
        for (int t=1; t<=H; ++t)
            leading[t]=(H+1-t)*(r-M*(t-1));
        // a and b are previous and current F (no column factorial).
        // The zero column loses its first term at beta=H.
        for (int j=0; 2*j<r; ++j) {
            int d=r-2*j;
            b[0]=(j ? -2*(a[2]*inv[H]%p)%p : 1);
            for (int t=1; t<=std::min(H,d); ++t) {
                // 2j(d+2-t) <= (r+1)^2/4 <= 2^22.
                // The combined coefficient bound before reduction is
                // 2^22*24*23 + 4096*25 + 24*(4096+264*24) < 2^32.
                // Each residue has absolute value below 2^31.
                Z m=leading[t]*b[t-1]+2*j*((t+1)*a[t+1]
                        +Z(H)*(t-1)*(d+2-t)*a[t]);
                b[t]=m%p*inv[t]%p;
            }
            // Z_1 = Z_H + (H-1)x^2. For m=d-t, k=floor(m/2),
            // w[H][m] = m! (H-1)^k/k!. Thus the contribution is
            // F_{j,t} times w[H][m]/j!, with u! restored after summing.
            for (int t=1; t<=std::min(d,cap+1); ++t)
                s[t]=(s[t]+b[t]*w[H][d-t]%p*ifact[j])%p;
            a=b;
        }
        for (int t=1; t<=cap+1; ++t)
            s[t]=s[t]*fact[(r-t)/2]%p;
        // s[t] = r! L(x^epsilon y_2^u E_t^+), epsilon=(r-t) mod 2.
        // In the odd case s[t+1] uses the same u, with epsilon=0.
        for (int t=1; t<=cap; ++t) {
            Z y=s[t];
            if ((r-t)%2)
                y=((q+2-H+2*t)*y+(t+1)*s[t+1])%p*inv[r-t-1]%p;
            answer[t]=(y+p)%p;
            assert(answer[t]);
        }
        return answer;
    }
};

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout),_O_BINARY);
#endif
    std::ios::sync_with_stdio(false);
    static const Moments<2147483647> first;
    static const Moments<2147483629> second;
    int cases=0, even=0, odd=0;
    for (int a : {13,14}) for (int b=a+1; b<=264; ++b) {
        if (std::gcd(a,b)!=1) continue;
        // Build the semigroup by forward closure. Track one representation
        // for each reachable degree, unique in the range below ab.
        const int f=a*b-a-b;
        std::vector<int> copies(f+1,-1);
        copies[0]=0;
        for (int n=0; n<=f; ++n) if (copies[n]>=0) {
            if (n+a<=f) copies[n+a]=copies[n]+1;
            if (n+b<=f) copies[n+b]=copies[n];
        }
        std::vector<std::tuple<int,int,int>> order;
        for (int q=b+1; q<=f; ++q) if (copies[q]<0) {
            int r=f-q, i=copies[r], j=(r-i*a)/b;
            assert(i>=0 && j>=0 && r==i*a+j*b && i<b && j<a);
            // r+ab has two representations, (i+b,j) and (i,j+a).
            int k=std::min((i+b+1)*(j+1),(i+1)*(j+a+1));
            if (k>a+11) order.emplace_back(i,j,q);
        }
        std::sort(order.begin(),order.end());
        for (auto [i,j,q]:order) for (int H:{a,b}) {
            int M=a+b-H, cap=a+11-H;
            if (cap<=0) continue;
            Row left=first.run(H,M,q,cap), right=second.run(H,M,q,cap);
            std::cout<<H<<' '<<M<<' '<<q<<' '<<cap;
            for (int t=1; t<=cap; ++t) {
                std::cout<<' '<<left[t]<<' '<<right[t];
                if ((i*a+j*b-t)%2) ++odd; else ++even;
            }
            std::cout<<'\n';
            ++cases;
        }
    }
    std::cout.flush();
    assert(std::cout.good());
    assert(cases==241439 && even==1322044 && odd==1327594);
    std::cerr<<"beta=H factors, even, odd, nonzero residues: "
             <<cases<<' '<<even<<' '<<odd<<' '<<2*(even+odd)<<'\n';
}
