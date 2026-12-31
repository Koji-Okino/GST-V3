// Existence-witness generator. Its search is not trusted by verify.py.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
const uint32_t D=42,P[5]={D*D*D*D,D*D*D,D*D,D,1};
void u16(ofstream&f,uint16_t n){f.put(n&255);f.put(n>>8);}
void u32(ofstream&f,uint32_t n){for(int j=0;j<4;j++)f.put((n>>(8*j))&255);}
int main(int argc,char**argv){
 assert(argc==3);ifstream in(argv[1]);assert(in);int n;in>>n;assert(n==13);
 vector<vector<uint32_t>> stages(1,vector<uint32_t>{0}),options;
 vector<unsigned char> seen(D*D*D*D*D);
 for(int k=0;k<n;k++){
  int size,count;in>>size>>count;vector<uint32_t> opts;
  for(int j=0;j<count;j++){uint32_t p=0;for(int a=0;a<5;a++){int x;in>>x;assert(0<=x&&x<=size);p+=P[a]*x;}opts.push_back(p);}
  options.push_back(opts);vector<uint32_t> next;
  for(auto s:stages.back())for(auto o:opts)if(!seen[s+o]){seen[s+o]=1;next.push_back(s+o);}
  for(auto s:next)seen[s]=0;
  sort(next.begin(),next.end());stages.push_back(move(next));
  cout<<"STAGE "<<k+1<<" "<<stages.back().size()<<"\n";
 }
 ofstream out(argv[2],ios::binary);assert(out);out.write("G331W001",8);u32(out,12645);u16(out,13);u16(out,18);
 int accepted=0,rejected=0;
 for(int a=0;a<=41;a++)for(int b=0;b<=41-a;b++)for(int c=0;c<=a;c++)for(int e=0;e<=41-a-b;e++)for(int f=0;f<=a-c;f++){
  if(2*b<a+e+2 || 2*c<42-a+f)continue;
  uint32_t s=a*P[0]+b*P[1]+c*P[2]+e*P[3]+f;
  if(!binary_search(stages.back().begin(),stages.back().end(),s)){
   assert(15<=a&&a<=25&&b==40-a&&c==a-1&&e==1&&f==1);rejected++;continue;
  }
  vector<int> choices(n,-1);
  for(int k=n-1;k>=0;k--){
   for(size_t j=0;j<options[k].size();j++){
    auto delta=options[k][j];if(s<delta)continue;auto prior=s-delta;
    if(binary_search(stages[k].begin(),stages[k].end(),prior)){choices[k]=j;s=prior;break;}
   }
   assert(choices[k]>=0);
  }
  assert(s==0);for(int x:{a,b,c,e,f})out.put(x);for(int x:choices)out.put(x);accepted++;
 }
 assert(accepted==12645&&rejected==11);assert(out);cout<<"PASS generated "<<accepted<<" witnesses; "<<rejected<<" exceptions\n";
}
