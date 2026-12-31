// Recordwise minimum-change dynamic program and positive witnesses.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
constexpr uint32_t D=42, S=D*D*D*D*D, P[5]={D*D*D*D,D*D*D,D*D,D,1};
struct Option {uint32_t key;uint8_t cost;};
struct Stage {vector<uint32_t> keys;vector<uint8_t> costs;vector<uint16_t> masks;};
int lookup(const Stage&s,uint32_t key){auto it=lower_bound(s.keys.begin(),s.keys.end(),key);return it!=s.keys.end()&&*it==key?int(it-s.keys.begin()):-1;}
void u16(ofstream&f,uint16_t n){f.put(n&255);f.put(n>>8);}
void u32(ofstream&f,uint32_t n){for(int j=0;j<4;j++)f.put((n>>(8*j))&255);}
int main(int argc,char**argv){
 assert(argc==4);ifstream in(argv[1]);assert(in);int n;in>>n;assert(n==9);
 vector<Stage> stages(1);stages[0]={{0},{0},{512}};
 vector<vector<Option>> options;vector<int> records;
 vector<uint8_t> cost(S,255);vector<uint16_t> mask(S);
 for(int k=0;k<n;k++){
  int rec,size,count;in>>rec>>size>>count;records.push_back(rec);vector<Option> opts;
  for(int j=0;j<count;j++){uint32_t key=0;for(int a=0;a<5;a++){int x;in>>x;assert(0<=x&&x<=size);key+=P[a]*x;}int c;in>>c;assert(c==0||c==1);opts.push_back({key,uint8_t(c)});}
  options.push_back(opts);const auto &old=stages.back();Stage next;
  for(size_t i=0;i<old.keys.size();i++)for(auto o:opts){
   uint32_t key=old.keys[i]+o.key;assert(key<S);uint8_t c=old.costs[i]+o.cost;
   if(cost[key]==255)next.keys.push_back(key);cost[key]=min(cost[key],c);
   mask[key]|=o.cost?((old.masks[i]&512)?uint16_t(1<<k):0):old.masks[i];
  }
  sort(next.keys.begin(),next.keys.end());
  for(auto key:next.keys){next.costs.push_back(cost[key]);next.masks.push_back(mask[key]);cost[key]=255;mask[key]=0;}
  stages.push_back(move(next));cout<<"STAGE "<<k+1<<" "<<stages.back().keys.size()<<"\n";
 }
 ofstream csv(argv[2]);csv<<"a,b,c,e,f,min_changes,one_change_mask\n";
 ofstream out(argv[3],ios::binary);out.write("G332W001",8);u32(out,12645);u16(out,9);u16(out,23);
 array<int,11> histogram{};int accepted=0,rejected=0;
 for(int a=0;a<=41;a++)for(int b=0;b<=41-a;b++)for(int c=0;c<=a;c++)for(int e=0;e<=41-a-b;e++)for(int f=0;f<=a-c;f++){
  if(2*b<a+e+2||2*c<42-a+f)continue;
  uint32_t key=a*P[0]+b*P[1]+c*P[2]+e*P[3]+f;int ix=lookup(stages.back(),key);
  csv<<a<<","<<b<<","<<c<<","<<e<<","<<f<<",";
  if(ix<0){csv<<"-1,0\n";rejected++;continue;}
  int best=stages.back().costs[ix];uint16_t m=stages.back().masks[ix];histogram[best]++;
  csv<<best<<","<<(best==1?(m&511):0)<<"\n";
  vector<int> choices(n,-1);uint32_t s=key;int remaining=best;
  for(int k=n-1;k>=0;k--){
   for(size_t j=0;j<options[k].size();j++){
    auto o=options[k][j];if(s<o.key||remaining<o.cost)continue;
    int prior=lookup(stages[k],s-o.key);
    if(prior>=0&&stages[k].costs[prior]+o.cost==remaining){choices[k]=j;s-=o.key;remaining-=o.cost;break;}
   }assert(choices[k]>=0);
  }assert(s==0&&remaining==0);
  for(int x:{a,b,c,e,f})out.put(x);for(int x:choices)u16(out,x);accepted++;
 }
 assert(accepted==12645&&rejected==11&&out&&csv);
 for(int i=0;i<10;i++)cout<<"MINIMUM "<<i<<" "<<histogram[i]<<"\n";
 cout<<"PASS generated "<<accepted<<" witnesses; "<<rejected<<" exceptions\n";
}
