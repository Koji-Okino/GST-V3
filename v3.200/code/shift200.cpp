// GST v3.200. Shifted basis (beta = 0), unscaled columns.
// Compute the binomial sums while running equation (38) of v3.199.
// j! and (u-j)! are divided out in the loop, u! is restored at the end.
// Each summand uses the remaining factorial (r-2j-l)! or (r-2j-l-1)!.
// With r < 4096, H <= 24 and M <= 264, the zero column is bounded by
// 24*4097^2*P + P^2 and the positive columns before modular reduction by
// (24*(4096+24*264)+4096*(25+24*4097))*P. Factorial, inverse and
// accumulation operations reduce before another multiplication.
// At each step int64_t suffices since P < 2^31.
#ifdef NDEBUG
#error Assertions required.
#endif
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <numeric>
using namespace std;
using L=int64_t;
using Row=array<L,26>;
template<L P>
struct Verify {
 L inv[4100],fac[4100],recip[4100];
 Verify(){
  inv[1]=fac[0]=recip[0]=1;
  for(int i=1;i<4100;i++){
   if(i>1)inv[i]=P-P/i*inv[P%i]%P;
   fac[i]=i*fac[i-1]%P;
   recip[i]=inv[i]*recip[i-1]%P;
  }
 }
 Row operator()(int H,int M,int Q,int cap)const{
  int r=H*M-H-M-Q;
  Row old{},cur{},even{},odd{},answer{};
  assert(H<25 && cap<=11 && r<4096);
  for(int j=0;2*j<r;j++){
   int d=r-j-j;
   cur[0]=j ? (L(H)*(d+2)*(d+1)*old[0]-2*old[2]%P*inv[H])%P:1;
   for(int t=1;t<=min(H,d);t++){
     L v=L(r-M*(t-1))*(H+1-t)*cur[t-1]
        +2*j*((t+1)*old[t+1]-L(H)*(d+2-t)*old[t]);
     cur[t]=v%P*inv[t]%P;
   }
   for(int l=1;l<=min(d,cap);l++){
    int u=(r-l)/2;
    L f=recip[j]*recip[u-j]%P;
    if((u-j)&1)f=-f;
    L first=cur[l]*fac[d-l]%P;
    even[l]=(even[l]+first*f)%P;
    if((r-l)&1)odd[l]=(odd[l]+cur[l+1]*fac[d-l-1]%P*f)%P;
   }
   old.swap(cur);
  }
  for(int l=1;l<=cap;l++){
   int u=(r-l)/2;
   L a=even[l];
   if((r-l)&1)a=((Q+2-H+2*l)*a+(l+1)*odd[l])%P*inv[2*u]%P;
   answer[l]=(a*fac[u]%P+P)%P;
   assert(answer[l]);
  }
  return answer;
 }
};
int main(){
 ios_base::sync_with_stdio(false);
 Verify<2147483647> v1;
 Verify<2147483629> v2;
 int n=0,count=0;
 for(int a=13;a<=14;a++)for(int b=a+1;b<=264;b++)if(gcd(a,b)==1){
  vector<array<int,3>> order;
  for(int j=1;j<a;j++)
   for(int Q=j*b-a;Q>b;Q-=a){
     int A=(j*b-Q)/a,B=a-j;
     if(A*B+min(a*A,b*B)>a+11)order.push_back({A,B,Q});
   }
  sort(order.begin(),order.end());
  for(auto v: order)for(int H : {a,b}){
    int cap=a+11-H,M=a+b-H,Q=v[2];
    if(cap<1)continue;
    Row r1=v1(H,M,Q,cap),r2=v2(H,M,Q,cap);
    cout<<H<<' '<<M<<' '<<Q<<' '<<cap;
    for(int l=1;l<=cap;l++)cout<<' '<<r1[l]<<' '<<r2[l];
    cout<<'\n';
    count+=cap;++n;
  }
 }
 assert(n==241439&&count==2649638);
}
