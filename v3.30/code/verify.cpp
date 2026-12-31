// Inductive closure verification, using propagation from all legal images.
// No optimality or termination assumption about the generator is used here.
#ifdef NDEBUG
#error "Keep assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using Matrix=array<array<int,10>,10>;
struct Edge{int y,a,b,c,row,digit;};
struct Label{int cost;Matrix m;};
int get8(istream&f){int c=f.get();assert(c>=0);return c;}
int word(istream&f){int a=get8(f);return a+256*get8(f);}
bool dominates(const Label&l,const Matrix&m,int cost,int a,int b){
 if(l.cost>cost)return false;
 for(int i=0;i<=a;i++)for(int j=0;j<=b;j++)if(l.m[i][j]>m[i][j])return false;
 return true;
}
Matrix step(const Matrix&m,const Edge&e,int a,int oldheight,int newheight){
 Matrix result{};
 for(int i=0;i<=a;i++){
  result[i].fill(1000000);
  for(int j=0;j<=oldheight;j++)if(j<=e.a||j>=e.b){
   int k=j<=e.a?j:j+e.c-e.b;
   assert(0<=k&&k<=newheight);
   result[i][k]=min(result[i][k],m[i][j]);
  }
  for(int j=1;j<=newheight;j++)result[i][j]=min(result[i][j],1+result[i][j-1]);
  for(int j=newheight-1;j>=0;j--)result[i][j]=min(result[i][j],1+result[i][j+1]);
 }
 return result;
}
int main(int argc,char**argv){
 assert(argc==3);ifstream model(argv[1]),cert(argv[2],ios::binary);
 char magic[8];cert.read(magic,8);assert(string(magic,8)=="F3.30C01");
 int cases;model>>cases;assert(cases==20&&word(cert)==cases);
 long long total_labels=0,total_transitions=0,terminal_labels=0;
 for(int index=0;index<cases;index++){
  int v,n,edges,p,q;model>>v>>n>>edges>>p>>q;
  vector<int> H(n);for(int&h:H){model>>h;assert(0<=h&&h<10);}
  vector<vector<Edge>> G(n);
  for(int i=0;i<edges;i++){int x;Edge e;model>>x>>e.y>>e.a>>e.b>>e.c>>e.row>>e.digit;G.at(x).push_back(e);}
  assert(word(cert)==v&&word(cert)==p&&word(cert)==q&&word(cert)==n&&word(cert)==H[p]);
  vector<vector<Label>> F(n);
  for(int x=0;x<n;x++){
   int count=word(cert);assert(count>0&&count<1000);
   for(int j=0;j<count;j++){
    Label a{};a.cost=get8(cert);
    for(int i=0;i<=H[p];i++)for(int k=0;k<=H[x];k++)a.m[i][k]=get8(cert);
    F[x].push_back(a);total_labels++;
   }
  }
  Matrix initial{};for(int i=0;i<=H[p];i++)for(int j=0;j<=H[p];j++)initial[i][j]=abs(i-j);
  assert(any_of(F[p].begin(),F[p].end(),[&](const Label&a){return dominates(a,initial,0,H[p],H[p]);}));
  for(int x=0;x<n;x++)for(const auto &a:F[x])for(const auto &e:G[x]){
   Matrix next=step(a.m,e,H[p],H[x],H[e.y]);
   bool found=any_of(F[e.y].begin(),F[e.y].end(),[&](const Label&b){return dominates(b,next,a.cost+1,H[p],H[e.y]);});
   assert(found);total_transitions++;
  }
  assert(F[q].size()==8);terminal_labels+=F[q].size();
 }
 model>>ws;assert(model.eof()&&cert.peek()==EOF);
 cout<<"PASS 20 initial states, "<<total_labels<<" certificate labels\n";
 cout<<"PASS "<<total_transitions<<" transition closures, "<<terminal_labels<<" terminal labels\n";
 cout<<"PASS complete certificate consumed\n";
}
