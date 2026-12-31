// Full-support local enumeration and a separate zero-cost convolution.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
constexpr uint32_t B=42, SIZE=B*B*B*B*B;
constexpr array<uint32_t,5> P={B*B*B*B,B*B*B,B*B,B,1};
using Count=array<int,5>;
struct Mark{int x,y;Count c;};
uint32_t encode(const Count&c){uint32_t n=0;for(int k=0;k<5;k++)n+=c[k]*P[k];return n;}
int smallkey(const Count&c){int n=0;for(int x:c)n=5*n+x;return n;}
Count decode(int key){Count c;for(int k=4;k>=0;k--){c[k]=key%5;key/=5;}return c;}
bool le(const Mark&a,const Mark&b){return a.x<=b.x&&a.y<=b.y;}
int main(int argc,char**argv){
 assert(argc==4);ifstream in(argv[1]);assert(in);array<array<int,4>,8> orders;
 for(auto&w:orders){for(int&x:w)in>>x;auto c=w;sort(c.begin(),c.end());assert((c==array<int,4>{0,1,2,3}));}
 int cases;in>>cases;assert(cases==20);vector<array<int,3>> shapes(cases);for(auto&s:shapes)for(int&x:s)in>>x;
 vector<int> heights(8);for(int&x:heights)in>>x;int nt;in>>nt;assert(nt==1962);vector<Count> profiles(nt);for(auto&t:profiles)for(int&x:t)in>>x;assert(in);
 ofstream localout(argv[2]);assert(localout);vector<uint64_t> common(3125);
 for(int n=0;n<cases;n++){
  auto[H,l,r]=shapes[n];assert(5<=l&&l<=r&&r<H&&6<=H&&H<=9);
  vector<Mark> S;
  for(int x=0;x<=H;x++)for(int y=0;y<=H;y++)if((x<=2&&y>=3)||(x>=4&&y<=2))
   S.push_back({x,y,{int(x<=2),int(l<=x&&x<=r&&y==1),int((x==1||x==2)&&y==4),int(x>r&&y==0),int(x==0&&y>=5)}});
  vector<uint64_t> kernel(3125);uint64_t count=0;
  for(auto&a:S)for(auto&b:S)for(auto&c:S){if(!le(b,c))continue;for(auto&d:S){if(!le(b,d))continue;
   array<Mark,4> m={a,b,c,d};count++;uint8_t left=0,right=0;
   for(int i=0;i<8;i++){
    bool okx=true,oky=true;for(int k=0;k<3;k++){okx&=m[orders[i][k]].x<=m[orders[i][k+1]].x;oky&=m[orders[i][k]].y<=m[orders[i][k+1]].y;}
    if(okx)left|=1<<i;if(oky)right|=1<<i;
   }
   assert(left&&right);Count t{};for(auto&m0:m)for(int k=0;k<5;k++)t[k]+=m0.c[k];uint64_t bits=0;
   for(int i=0;i<8;i++)if(left>>i&1)bits|=uint64_t(right)<<(8*i);
   kernel[smallkey(t)]|=bits;
  }}
  if(n==0)common=kernel;else assert(common==kernel);
  localout<<"CASE "<<n<<" "<<H<<" "<<l<<" "<<r<<" "<<count<<"\n";
  for(int k=0;k<3125;k++)if(kernel[k]){for(int x:decode(k))localout<<x<<" ";localout<<kernel[k]<<"\n";}
  cout<<"SUPPORT "<<n<<" "<<S.size()<<" "<<count<<"\n";
 }
 vector<uint8_t> seen(SIZE,0);vector<uint32_t> old={0};int total=0;
 for(int h:heights){
  vector<uint32_t> options;for(int c=0;c<=h;c++){options.push_back(encode({h,0,c,0,0}));options.push_back(encode({h,0,0,0,c}));options.push_back(encode({0,c,0,0,0}));options.push_back(encode({0,0,0,c,0}));}
  sort(options.begin(),options.end());options.erase(unique(options.begin(),options.end()),options.end());assert(options.size()==4*h+2);
  vector<uint32_t> next;
  for(auto a:old)for(auto b:options){uint32_t k=a+b;assert(k<SIZE);if(!seen[k]){seen[k]=1;next.push_back(k);}}
  sort(next.begin(),next.end());for(auto k:next)seen[k]=0;old=move(next);total+=h;cout<<"ZERO_STAGE "<<total<<" "<<old.size()<<"\n";
 }
 assert(total==37);for(auto k:old)seen[k]=1;
 ofstream out(argv[3]);assert(out);out<<"a,b,c,e,f,ordered_pair_mask\n";
 for(auto&t:profiles){uint64_t mask=0;for(int k=0;k<3125;k++)if(common[k]){Count u=decode(k),residual;bool ok=true;for(int j=0;j<5;j++){residual[j]=t[j]-u[j];ok&=residual[j]>=0;}if(ok&&seen[encode(residual)])mask|=common[k];}
  for(int x:t)out<<x<<",";out<<mask<<"\n";
 }
 assert(localout&&out);cout<<"PASS 20 full supports and "<<profiles.size()<<" convolution masks\n";
}
