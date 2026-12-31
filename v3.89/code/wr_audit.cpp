// Second Wronskian calculation. Input rows are profile and signed word.
// Use one bit for each sample, enumerating changes from a visible anchor.
#include <sys/resource.h>
#include <bits/stdc++.h>
using namespace std;
int a[15],b[15],w[15],q[15],d,k,word[19],sz,sig[19],pairs[5][5],bits[15],observed[15][19];
bool invis[15][15];
int pop(int x){return __builtin_popcount(x);}
struct Q{
 int e[3][2],role[15],deg,idx;
 void setup(int missing){
  idx=missing;vector<int> v;for(int i=0;i<5;i++)if(i!=missing)v.push_back(i);fill(role,role+15,-1);
  for(int m=0;m<3;m++){
   e[m][0]=pairs[v[0]][v[m+1]];e[m][1]=pairs[v[(m+1)%3+1]][v[(m+2)%3+1]];
   for(int f:e[m])role[f]=m;
  }
  int t=0;
  for(int u=0;u<3;u++)for(int f:e[u])t+=w[f];
  int h=0;for(int f:e[0])h+=2*w[f]+q[f];deg=2*h-2-t;
 }
};
Q qs[5];
struct EdgeSign{
 int vals[19],e,r,ids[19],t;vector<int> masks;
 void recurse(int depth,int prev,int room,int mask){
  if(depth==t){masks.push_back(mask);return;}
  int l=ids[depth],val=vals[depth];
  if(val<0||val==prev)recurse(depth+1,prev,room,mask|(prev<<l));
  if(room&&(val<0||val!=prev))recurse(depth+1,prev^1,room-1,mask|((prev^1)<<l));
 }
 void setup(int f,int req){
  e=f;t=0;masks.clear();
  int start=0;while(start<sz&&observed[e][start]<0)start++;
  if(start==sz){
   // No visible sample. Enumerate the signs on the requested positions
   // and test the closing interval directly.
   for(int mask=req;;mask=(mask-1)&req){
    int first=-1,last=-1,changes=0;
    for(int i=0;i<sz;i++)if(req&(1<<i)){
     int bit=(mask>>i)&1;
     if(first<0)first=bit;
     if(last>=0 && last!=bit)changes++;
     last=bit;
    }
    if(first>=0 && last!=(first^(q[e]&1)))changes++;
    if(changes<=q[e])masks.push_back(mask);
    if(!mask)break;
   }
   return;
  }
  for(int j=1;j<=sz;j++){
   int l=(start+j)%sz,s=observed[e][l];
   if(s<0&&!(req&(1<<l)))continue;
   if(s>=0&&l<=start)s^=q[e]&1;
   ids[t]=l;vals[t]=s;t++;
  }
  recurse(0,observed[e][start],q[e],0);
  for(int &m:masks)m=(m^((1<<(start+1))-1)*(q[e]&1))&req;
  sort(masks.begin(),masks.end());masks.erase(unique(masks.begin(),masks.end()),masks.end());
 }
}edge[15];
int need[15],pre[15];
void initword(){
 for(int e=5;e<15;e++){
  int flip=0;need[e]=0;
  for(int j=0;j<sz;j++){
   int x=word[j];
   if(invis[e][x]){
    observed[e][j]=-1;
    if(x>=5)need[e]|=1<<j;
    flip^=1;
   }else observed[e][j]=flip^(sig[j]<0)^((bits[x]>>b[e])&1);
  }
  edge[e].setup(e,need[e]);
 }
}
int variants[3][1<<14],sizes[3];
bool wrtest(const Q &z){
 int typ[3]={},letters=0,base=0,num=0;
 for(int j=0;j<sz;j++){
  int x=word[j],m=z.role[x];if(m<0)continue;
  int v=(m+1)%3;int u=observed[z.e[v][0]][j]^observed[z.e[v][1]][j]^(m==1)^(v==1)^(num&1);num++;
  if(u)base|=1<<j;
  letters|=1<<j;typ[m]|=1<<j;
 }
 if(!letters)return true;
 int nn=0,idx[20];for(int j=0;j<sz;j++)if(letters&(1<<j))idx[nn++]=j;
 for(int m=0;m<3;m++){
  auto &A=edge[z.e[m][0]].masks,&B=edge[z.e[m][1]].masks;
  if(A.empty()||B.empty())return false;

  int s=0;
  for(int x:A)for(int y:B){int v=(x^y)&typ[m];bool ok=true;for(int j=0;j<s;j++)if(variants[m][j]==v){ok=false;break;}if(ok){variants[m][s++]=v;if(s>=(1<<14))abort();}}
  sizes[m]=s;
 }
 for(int i=0;i<sizes[0];i++)for(int j=0;j<sizes[1];j++)for(int l=0;l<sizes[2];l++){
  int zsign=base^variants[0][i]^variants[1][j]^variants[2][l];
  int flips=0,prev=(zsign>>idx[nn-1])^(z.deg&1);
  for(int jj=0;jj<nn;jj++){int val=zsign>>idx[jj];flips+=(prev^val)&1;prev=val;}
  if(flips<=z.deg)return true;
 }
 return false;
}
int main(){
 rlimit limit{};
 if(getrlimit(RLIMIT_AS,&limit)) return 2;
 limit.rlim_cur=min<rlim_t>(limit.rlim_cur,27500000000ULL);
 if(setrlimit(RLIMIT_AS,&limit)) return 2;
 int h=5;for(int i=0;i<5;i++){bits[i]=1<<i;for(int j=i+1;j<5;j++)a[h]=i,b[h]=j,pairs[i][j]=pairs[j][i]=h,bits[h++]=(1<<i)|(1<<j);}
 for(int e=5;e<15;e++)for(int x=0;x<15;x++)invis[e][x]=pop(bits[e]&bits[x])!=1;
 string line,prof,prev;
 while(cin>>prof>>line){
  if(prof.size()!=15 || line.empty() || line.size()>19)return 3;
  if(prof!=prev){
   prev=prof;
   for(int i=0;i<15;i++)w[i]=prof[i]-48;
   for(int e=5;e<15;e++){q[e]=9;for(int i=0;i<15;i++)if(invis[e][i])q[e]-=w[i];}
   for(int i=0;i<5;i++)qs[i].setup(i);
  }
  sz=line.size();
  for(int j=0;j<sz;j++){
   word[j]=toupper(line[j])-'A';
   if(word[j]<0||word[j]>14)return 4;
   sig[j]=isupper(line[j])?1:-1;
  }
  initword();bool ok=true;
  for(int i=0;i<5;i++)if(!wrtest(qs[i]))ok=false;
  if(ok)cout<<prof<<" "<<line<<"\n";
 }
}
