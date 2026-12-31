// Optional search for short certificates. Input is the output of words.cpp.
// Each invisible split with unused weight gives a digit in a base-four key.
#include<bits/stdc++.h>
#include<sys/resource.h>
using namespace std;
int w[15],m[15],k[25],s[25],n,h[45][15],q[45];
struct Plane{ int a;int mask; int end[20]={},beg[20]={}; };
// At the left end of a gap count an early root, at its right end a late root.
// For either direction, l is the prefix count for G minus that for H.
// ss means that some distance is strictly larger for H.
int witness(initializer_list<int> fields){
 int sep=0;
 for(int x:fields){if(sep++)cout<<' ';cout<<x;}
 cout<<'\n';return 1;
}
int test(){
 vector<Plane> P;
 for(int i=0;i<45;i++){
  int j=0,mask=0;
  for(int x=0;x<15;x++)if(!h[i][x]&&m[x]!=w[x])mask|=1<<(2*x);
  while(j<n&&!h[i][k[j]])++j;
  if(j==n) continue;
  int r=q[i]; Plane p{i,mask}; int last=j;
  for(int y=1;y<=n;y++){
   int b=(j+y)%n;
   if(!h[i][k[b]])continue;
   int sg=s[b]*s[last]*h[i][k[b]]*h[i][k[last]];
   if((b-last)%2)sg=-sg;
   if(sg>0){r--;p.beg[last]++;p.end[b]++;}
   last=b;
  }
  if(r<0)abort();
  if(!r)P.push_back(p);
 }
 for(auto &a:P)for(auto&b:P){
  if(a.a==b.a||a.mask!=b.mask)continue;
  auto A=h[a.a],B=h[b.a];
  for(int x=0;x<n;x++)if(A[k[x]]&&B[k[x]]){
   bool pos[20]={},strict[20]={};
   for(int dir:{1,-1}){
    int l=0;bool ss=false;
    for(int t=1;t<n;t++){
     int y=(x+n+dir*t)%n,last=(y+n-dir)%n;
     l-=(dir>0?a.beg[last]:a.end[last]);
     if(l<0)break;
     if(l|| (dir>0?a.beg[last]:a.end[last]))ss=true;
     l+=(dir>0?b.end[y]:b.beg[y]);
     if(l)ss=true;
     if(!l&&A[k[y]]&&B[k[y]]){
      int d=abs(A[k[x]]*B[k[y]])-abs(B[k[x]]*A[k[y]]);
      if(dir==1){pos[y]=d<=0;strict[y]=ss||d<0;}
      else if(pos[y]&&(ss||strict[y]))return witness({1,x,y,a.a,b.a});
     }
     l+=(!B[k[y]])-(!A[k[y]]);
     if(l<0)break;
     if(l)ss=true;
    }
   }
  }
 }
 // Group unordered pairs (allowing repetition) by hidden factors.
 struct Prod {int mask;const Plane *a,*b; int visible;};
 vector<Prod> products;
 for(auto &a:P)for(auto &b:P)if(a.a<=b.a){
  int obs=0;for(int t=0;t<n;t++)if(h[a.a][k[t]]&&h[b.a][k[t]])obs|=1<<t;
  if(obs&(obs-1))products.push_back({a.mask+b.mask,&a,&b,obs});
 }
 sort(products.begin(),products.end(),[](const Prod&u,const Prod&v){return tie(u.mask,u.a->a,u.b->a)<tie(v.mask,v.a->a,v.b->a);});
 for(int base=0,ext;base<(int)products.size();base=ext){
  for(ext=base+1;ext<(int)products.size()&&products[ext].mask==products[base].mask;++ext);
  for(int i=base;i<ext;i++)for(int j=base;j<ext;j++){
   auto &u=products[i],&v=products[j];
   int obs=u.visible&v.visible;
   if(!(obs&(obs-1))||u.a==v.a||u.a==v.b||u.b==v.a||u.b==v.b)continue;
   auto A=h[u.a->a],B=h[u.b->a],C=h[v.a->a],D=h[v.b->a];
   for(int z=obs;z;z&=z-1){
    int x=__builtin_ctz(z);
    int good=0,strict=0;
    for(int dir:{1,-1}){
     int l=0;bool ss=false;
     for(int t=1;t<n;t++){
      int y=(x+n+dir*t)%n,last=(y+n-dir)%n;
      int f=dir>0?u.a->beg[last]+u.b->beg[last]:u.a->end[last]+u.b->end[last];
      l-=f;
      if(l<0)break;
      l+=dir>0?v.a->end[y]+v.b->end[y]:v.a->beg[y]+v.b->beg[y];
      ss|=l||f;
      if(!l&&(obs>>y&1)){
       if(dir==1){
        int d=abs(A[k[x]]*B[k[x]]*C[k[y]]*D[k[y]])-abs(C[k[x]]*D[k[x]]*A[k[y]]*B[k[y]]);
        if(d<=0)good|=1<<y;
        if(ss||d<0)strict|=1<<y;
       }
       else if((good>>y&1)&&(ss||(strict>>y&1)))return witness({2,x,y,u.a->a,u.b->a,v.a->a,v.b->a});
      }
      l+=(!C[k[y]])+(!D[k[y]])-(!A[k[y]])-(!B[k[y]]);
      if(l<0)break;
      if(l)ss=true;
     }
     if(!good)break;
    }
   }
  }
 }
 return 0;
}
int main(){
 rlimit r{}; if(getrlimit(RLIMIT_AS,&r))return 2;
 r.rlim_cur=min<rlim_t>(r.rlim_cur,27500000000ULL);
 if(setrlimit(RLIMIT_AS,&r))return 2;
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int id=0;
 for(array<int,5>c: {array<int,5>{-1,0,0,0,1},{-1,-1,0,1,1},{-2,-1,1,1,1}}){
 do{ if(*find_if(c.begin(),c.end(),[](int j){return j!=0;})<0&&*min_element(c.begin(),c.end())!=-2)continue;
 int z=0;for(int j:c)h[id][z++]=j;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)h[id][z++]=c[i]+c[j];++id;
 }while(next_permutation(c.begin(),c.end()));}
 string word,p;int cnt=0,orig=0;
 while(cin>>word){
  if(word[0]=='>'){
   if(orig)cerr<<p<<" "<<orig<<" "<<cnt<<endl;
   p=word.substr(1);cnt=orig=0;
   for(int i=0;i<15;i++)w[i]=p[i]-48;
   for(int i=0;i<45;i++){q[i]=9;for(int j=0;j<15;j++)if(!h[i][j])q[i]-=w[j];}continue;
  }
  n=word.size();fill(m,m+15,0);for(int i=0;i<n;i++){k[i]=toupper(word[i])-'A';s[i]=isupper(word[i])?1:-1;m[k[i]]++;}
  orig++;if(!test()){cnt++;cout<<"0\n";}
 }
 cerr<<p<<" "<<orig<<" "<<cnt<<endl;
}
