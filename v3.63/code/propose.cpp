// GST v3.63. Propose integer thresholds and dyadic witnesses.
// Only verify.py certifies the results. Run on Linux with extended long double.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sys/resource.h>

using Real = long double;
using Integer = long long;
constexpr Real denominator = 2305843009213693952.L;  // 2^61

Real stirling_correction(Real x) {
    Real t = 1/x, y = t*t;
    return t*(1.L/12 + y*(-1.L/360 + y*(1.L/1260 +
              y*(-1.L/1680 + y*(1.L/1188 - y*691.L/360360)))));
}

struct Trial {
    Integer order, k;
    Real value, level;
};

Trial estimate(Integer d, Integer j, Real target_override=0) {
    Real p = j-.5L, r = sqrtl(p), q = d/p;
    // Expand -log(1-q) starting at degree two to avoid cancellation.
    Real a = 0;
    for (int n=(d<1000 ? 22 : 12); n>=2; --n) a = (a+1.L/n)*q;
    Real norm = logl(q)+(d+.5L)*q-(p-d-.5L)*(q*a)
              + stirling_correction(p-d)-stirling_correction(p);

    // Target log(Delta B / p). The closest row uses a smaller offset.
    Real offset = .001L/(p*p)+(d==95352 ? 3.1595e-14L : 5e-14L);
    Real target = target_override ? target_override : log1pl(offset), u = 1.7L;
    for (int h=0; h<14; ++h) {
        Real D = u*(u+(d-1)/r)-1;
        Real diff = norm+(d-1)*log1pl(u/r)+logl(D)-target;
        u -= diff/((d-1)/(r+u)+(2*u+(d-1)/r)/D);
        if (fabsl(diff)<1e-18L) break;
    }
    assert(u>1 && u<2.5L);
    Integer k = (Integer)ceill((u-1)*denominator/3);
    u = 1+3*k/denominator;
    Real D = u*(u+(d-1)/r)-1;
    Real B = expl(norm+(d-1)*log1pl(u/r));

    // A short Taylor approximation is enough for the search.
    Real mu = (-2.L/3+8.L/(405*p)+1.L/(80*p*p))/r, t = u-mu, m = 1+mu/r;
    Real b[93] = {0,1};
    for (int n=1; n<92; ++n)
        b[n+1] = ((n==1 ? 1.L/r : 0)-(mu+n/r)*b[n]-b[n-1])/(m*(n+1));
    Real g = 0;
    for (int n=92; n>=0; --n) g = g*t+b[n];
    return {j, k, (g*u/(1+u/r)-1)/B, 1/(D*B)};
}

int main() {
    struct rlimit lim;
    if (getrlimit(RLIMIT_AS,&lim)) return 1;
    lim.rlim_cur = std::min(lim.rlim_cur,(rlim_t)27500000000ULL);
    if (setrlimit(RLIMIT_AS,&lim)) return 1;
    Integer j = 49, prev = 33;
    for (Integer d=5; d<=100000; ++d) {
        Trial left, right = estimate(d,2*j-prev);
        if (right.value<=1) {
            do {
                left = right;
                right = estimate(d,right.order+1);
            } while (right.value<=1);
        } else {
            left = estimate(d,right.order-1);
            while (left.value>1) {
                right = left;
                left = estimate(d,right.order-1);
            }
        }
        if (left.value>=left.level || left.level>=1) return 2;
        prev = j;
        j = right.order;
        if (d<10000) continue;
        Real p=j-1.5L;
        auto near=estimate(d,j-1,-logl(left.value)-1e-16L-0.1L/(p*p));
        near=estimate(d,j-1,-logl(near.value)-1e-16L-0.1L/(p*p));
        printf("%lld,%lld,%lld,%lld\n",d,j,near.k,right.k);
    }
}
