// RUP-to-hinted-proof conversion. Deletions affect search only; output is trimmed.
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <string>
using namespace std;
struct DB {
 vector<vector<int>> c{{}}, hints{{}}; vector<int> p{0}, q{0}, units;
 vector<char> active{0}; vector<vector<int>> watch; int nv;
 unordered_map<string,vector<int>> lookup;
 DB(int n):watch(2*n+2),nv(n){}
 int ix(int l){return 2*abs(l)+(l<0);}
 string key(vector<int> a){sort(a.begin(),a.end());string s;for(int l:a)s+=to_string(l)+",";return s;}
 int add(vector<int> a,vector<int> h={}){
  int id=c.size(); c.push_back(a);hints.push_back(h);p.push_back(0);q.push_back(a.size()>1?1:0);active.push_back(1);
  lookup[key(a)].push_back(id);
  if(a.size()<2)units.push_back(id);else {watch[ix(a[0])].push_back(id);watch[ix(a[1])].push_back(id);}return id;
 }
 void del(vector<int>a){auto &s=lookup[key(a)];while(!s.empty()&&!active[s.back()])s.pop_back();if(!s.empty()){active[s.back()]=0;s.pop_back();}}
 vector<int> propagate(const vector<int>&a){
  vector<signed char> val(nv+1,0);vector<int> trail,h,reason(nv+1,0);
  auto value=[&](int l){return (int)val[abs(l)]*(l>0?1:-1);};
  auto assign=[&](int l,int why=0){int x=abs(l),z=(l>0?1:-1);if(val[x]==-z)return false;if(!val[x]){val[x]=z;reason[x]=why;trail.push_back(l);}return true;};
  auto finish=[&](int conflict){
   vector<char> needed(c.size(),0);vector<int> stack{conflict};
   while(!stack.empty()){int id=stack.back();stack.pop_back();if(needed[id])continue;needed[id]=1;for(int l:c[id])if(value(l)==-1&&reason[abs(l)])stack.push_back(reason[abs(l)]);}
   vector<int> out;for(int id:h)if(needed[id])out.push_back(id);return out;
  };
  for(int l:a)if(!assign(-l))throw runtime_error("tautological proof addition");
  for(int id:units)if(active[id]){if(c[id].empty()){h.push_back(id);return finish(id);}int l=c[id][0];if(value(l)==1)continue;h.push_back(id);if(!assign(l,id))return finish(id);}
  for(size_t head=0;head<trail.size();++head){int bad=-trail[head];auto &w=watch[ix(bad)];size_t j=0;
   while(j<w.size()){
    int id=w[j];if(!active[id]){w[j]=w.back();w.pop_back();continue;}
    auto &d=c[id];int *f=(d[p[id]]==bad?&p[id]:&q[id]);int other=(f==&p[id]?q[id]:p[id]);
    if(d[*f]!=bad)throw runtime_error("watch invariant");
    if(value(d[other])==1){++j;continue;}
    int replacement=-1;for(int k=0;k<(int)d.size();++k)if(k!=*f&&k!=other&&value(d[k])!=-1){replacement=k;break;}
    if(replacement>=0){*f=replacement;w[j]=w.back();w.pop_back();watch[ix(d[replacement])].push_back(id);continue;}
    h.push_back(id);if(!assign(d[other],id))return finish(id);++j;
   }
  }
  throw runtime_error("proof addition is not RUP");
 }
};
int main(int argc,char**argv){try{
 if(argc!=4)throw runtime_error("usage: rup_hints input.cnf input.drup output.json");
 ifstream f(argv[1]);string line;int nv=0,nc=0;vector<vector<int>> input;
 while(getline(f,line)){if(line.empty()||line[0]=='c')continue;if(line[0]=='p'){string p,cnf;istringstream s(line);s>>p>>cnf>>nv>>nc;continue;}istringstream s(line);int l;vector<int> c;while(s>>l&&l)c.push_back(l);input.push_back(c);}
 if(nv<=0||nc!=(int)input.size())throw runtime_error("bad CNF header");DB db(nv);for(auto c:input)db.add(c);
 ifstream pf(argv[2]);int count=0,last=0;while(getline(pf,line)){if(line.empty())continue;bool deletion=line[0]=='d';istringstream s(deletion?line.substr(1):line);vector<int> c;int l;while(s>>l&&l)c.push_back(l);if(deletion){db.del(c);continue;}auto h=db.propagate(c);last=db.add(c,h);++count;if(count%20000==0)cerr<<"checked "<<count<<" additions\n";}
 if(!last||!db.c[last].empty())throw runtime_error("no final empty clause");
 vector<char> used(db.c.size(),0);vector<int> todo{last};while(!todo.empty()){int id=todo.back();todo.pop_back();if(id<=nc||used[id])continue;used[id]=1;for(int h:db.hints[id])todo.push_back(h);}
 vector<int> remap(db.c.size(),0);for(int i=1;i<=nc;++i)remap[i]=i;int next=nc;for(int i=nc+1;i<(int)used.size();++i)if(used[i])remap[i]=++next;
 ofstream out(argv[3]);out<<"[";bool first=true;auto vec=[&](const vector<int>&a,bool ids){out<<"[";for(size_t j=0;j<a.size();++j){if(j)out<<",";out<<(ids?remap[a[j]]:a[j]);}out<<"]";};
 for(int i=nc+1;i<(int)used.size();++i)if(used[i]){if(!first)out<<",";first=false;out<<"{\"clause\":";vec(db.c[i],false);out<<",\"hints\":";vec(db.hints[i],true);out<<"}";}out<<"]\n";
 cout<<"PASS "<<count<<" RUP additions; retained "<<next-nc<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}}
