// GST v3.200. Coprime factors at s=11. Equations (38),(53) of v3.199.
// Output each predicted nonzero scalar reduced at two primes.
// Individual rows are retained in memory only until the factor is complete.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>

namespace {
using I = std::int64_t;
constexpr int bound = 4096;
using Answers = std::array<I,12>;

template<I P>
Answers centered(int H, int M, int Q, int cap) {
    // Inverses modulo the prime P. All divisors are strictly below P.
    static const auto inverse = [] {
        std::array<I,bound> v{};
        v[1] = 1;
        for (int i=2; i<bound; ++i) {
            v[i] = P - (P/i)*v[P%i]%P;
            assert(i*v[i]%P == 1);
        }
        return v;
    }();
    const int r = H*M-H-M-Q;
    assert(13<=H && H<=24 && 13<=M && M<265 && Q>std::max(H,M));
    assert(1<=cap && cap<=11 && 13<=r && r<bound);
    // Store G_{j,t}=t! F_{j,t}, with beta=1. Column t needs its
    // current left neighbor and the old columns t and t+1. Use one
    // array, updating in ascending order and keeping column H+1 zero.
    // Keep signed residues in (-P,P). For r<4096 and P<2^31:
    // zero-column factor <24*4097^2, positive-column factors bounded
    // by 24*(4096+264*24), 4096*24*4097 and 4096. Their weighted
    // sums fit in signed 64 bits. Inverse products separately fit.
    std::array<I,26> f{}, lead{};
    Answers ans{};
    for (int t=1; t<=H; ++t) lead[t]=I(H+1-t)*(r-M*(t-1));
    int seen=0;
    for (int j=0; 2*j<r; ++j) {
        const int d = r-2*j;
        if (j==0) f[0]=1;
        else f[0]=(I(H-1)*(d+1)*(d+2)*f[0]-f[2]*inverse[H])%P;
        for (int t=1; t<=std::min(H,d); ++t) {
            const I second = I(2*j)*(H-t)*(d+2-t);
            // Multiplication of (38) by (t-1)! absorbs the leading
            // factor t only on the current row. The two terms from
            // the preceding row still require the divisor t.
            const I correction=(2*j*f[t+1]-second*f[t])%P;
            f[t]=(lead[t]*f[t-1]+correction*inverse[t])%P;
        }
        // Only l=d or d-1 is final at this row. Undo l! and,
        // when needed, the extra 2j of (53).
        for (int l=std::max(1,d-1); l<=std::min(d,cap); ++l) {
            I z=f[l];
            if (l!=d) {
                assert(j>0);
                z=((Q+2-H+2*l)*z+f[l+1])%P;
                z=z*inverse[2*j]%P;
            }
            for (int t=2; t<=l; ++t) z=z*inverse[t]%P;
            assert(!(seen & (1<<l)));
            seen|=1<<l;
            ans[l]=(z+P)%P;
        }
    }
    assert(seen==(1<<(cap+1))-2);
    return ans;
}

void emit(int H, int M, int Q, int cap) {
    const auto first=centered<2147483647>(H,M,Q,cap);
    const auto second=centered<2147483629>(H,M,Q,cap);
    std::cout<<H<<' '<<M<<' '<<Q<<' '<<cap;
    for (int l=1; l<=cap; ++l)
        std::cout<<' '<<first[l]<<' '<<second[l];
    std::cout<<'\n';
}
}

int main() {
    std::ios::sync_with_stdio(false);
    for (int a : {13,14}) for (int b=a+1; b<265; ++b) {
        if (std::gcd(a,b)!=1) continue;
        for (int A=1; A<b; ++A) for (int B=1; B<a; ++B) {
            const int Q=a*b-A*a-B*b;
            if (Q<=b || A*B+std::min(a*A,b*B)<=a+11) continue;
            emit(a,b,Q,11);
            if (b<=a+10) emit(b,a,Q,a+11-b);
        }
    }
}
