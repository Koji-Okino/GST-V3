#ifdef NDEBUG
#error "Keep assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using Mat=array<array<int,10>,10>;
struct Edge{int y,a,b,c,r,d;};
struct Label{int x,t,parent,ei;Mat m;};
bool le(const Mat&a,const Mat&b,int rows,int cols){
 for(int i=0;i<=rows;i++)for(int j=0;j<=cols;j++)if(a[i][j]>b[i][j])return false;
 return true;
}
Mat update(const Mat&m,Edge e,int nr,int nc,int oldc){
 Mat z{};
 for(int i=0;i<=nr;i++)for(int j=0;j<=nc;j++){
  int best=100000;
  for(int k=0;k<=oldc;k++)if(k<=e.a||k>=e.b){
   int newk=k<=e.a?k:k+e.c-e.b;
   best=min(best,m[i][k]+abs(newk-j));
  }
  z[i][j]=best;
 }
 return z;
}
static ofstream cert;
static void put8(int x){assert(0<=x && x<256);cert.put(static_cast<char>(x));}
static void word(int x){assert(0<=x && x<65536);put8(x%256);put8(x/256);}
int main(int argc,char**argv){
 assert(argc==4);ifstream in(argv[1]);ofstream out(argv[3]);cert.open(argv[2],ios::binary);int nc;in>>nc;
 cert.write("F3.30C01",8);word(nc);
 for(int cc=0;cc<nc;cc++){
  int end,n,m,p,q;in>>end>>n>>m>>p>>q;
  vector<int> H(n);for(int&h:H)in>>h;
  vector<vector<Edge>> G(n);
  for(int k=0;k<m;k++){int x;Edge e;in>>x>>e.y>>e.a>>e.b>>e.c>>e.r>>e.d;G[x].push_back(e);}
  Mat initial{};for(int i=0;i<=H[p];i++)for(int j=0;j<=H[p];j++)initial[i][j]=abs(i-j);
  vector<Label> Q{{p,0,-1,-1,initial}};
  vector<vector<int>> fronts(n);
  for(size_t k=0;k<Q.size();k++){
   Label z=Q[k];auto &f=fronts[z.x];
   if(any_of(f.begin(),f.end(),[&](int id){return le(Q[id].m,z.m,H[p],H[z.x]);}))continue;
   f.push_back(k);
   for(int j=0;j<int(G[z.x].size());j++){
    Edge e=G[z.x][j];Mat next=update(z.m,e,H[p],H[e.y],H[z.x]);
    auto &a=fronts[e.y];
    if(any_of(a.begin(),a.end(),[&](int id){return le(Q[id].m,next,H[p],H[e.y]);}))continue;
    assert(Q.size()<1000000);
    Q.push_back({e.y,z.t+1,int(k),j,next});
   }
  }
  word(end);word(p);word(q);word(n);word(H[p]);
  for(int x=0;x<n;x++){
   word(fronts[x].size());
   for(int id:fronts[x]){
    put8(Q[id].t);
    for(int i=0;i<=H[p];i++)for(int j=0;j<=H[x];j++)put8(Q[id].m[i][j]);
   }
  }
  out<<end<<' '<<p<<' '<<q<<' '<<H[p]<<' '<<fronts[q].size()<<'\n';
  int inconsistent=0;
  for(int id:fronts[q]){
   vector<int> path;map<int,int> digits;bool good=true;
   for(int k=id;k>=0;k=Q[k].parent){
    path.push_back(Q[k].x);
    if(Q[k].parent>=0){auto e=G[Q[Q[k].parent].x][Q[k].ei];if(e.r>=0){if(digits.count(e.r)&&digits[e.r]!=e.d)good=false;digits[e.r]=e.d;}}
   }
   inconsistent+=!good;
   reverse(path.begin(),path.end());out<<Q[id].t<<' '<<int(good)<<' '<<path.size();for(int x:path)out<<' '<<x;out<<'\n';
   for(int i=0;i<=H[p];i++){for(int j=0;j<=H[q];j++)out<<Q[id].m[i][j]<<' ';out<<'\n';}
  }
  cerr<<end<<' '<<p<<' '<<q<<" labels "<<Q.size()<<" front "<<fronts[q].size()<<" inconsistent "<<inconsistent<<'\n';
 }
}
