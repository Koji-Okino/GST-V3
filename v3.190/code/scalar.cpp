#include "moments.hpp"
struct Entry{int y,ab,q,c;};
struct Data{VV ids;vector<Entry> terms;};
Data dataSet[7];
const int length=336;
void loadfile(int h){
 ifstream in("template.txt");
 map<V,int> keys;
 for(int i=0;i<7;i++){
   auto &A=dataSet[i];
   map<V,int> mp;
   V t(4);int d,c;
   while(in>>t[0]&&t[0]>=0){
     in>>t[1]>>t[2]>>t[3]>>d;
     V l;for(int a=2;a<=9;a++){int n;in>>n;for(int m=0;m<n;m++)l.push_back(a);}
     in>>c; assert(in && c>=0 && c<P && d>=0 && d<50);
     int y=mp.emplace(l,mp.size()).first->second;
     int k=keys.emplace(t,keys.size()).first->second;
     A.terms.push_back({y,k,d,c});
   }
   assert(mp.size()==(i==0?120:177));
   for(int j=0;wt[j]<=h;j++){
     V row(mp.size());for(auto &k:mp){
       V z=parts[j];z.insert(z.end(),k.first.begin(),k.first.end());row[k.second]=at(z);
     }
     A.ids.push_back(move(row));
   }
 }
 assert(keys.size()==length && keys.count(V(4,0)));
}
int check(triple t,const V& f){
 U powers[50];powers[0]=1;for(int i=1;i<50;i++)powers[i]=powers[i-1]*t.q%P;
 vector<array<U,length>> pivots(length);
 vector<int> ix;
 for(auto &A:dataSet){
   vector<array<U,length>> poly(A.ids[0].size());
   for(auto e:A.terms)poly[e.y][e.ab]+=e.c*powers[e.q];
   for(auto &row:poly)for(U &b:row)b%=P;
   int id=0;
   for(auto &row:A.ids){
     if(wt[id++]+(&A==dataSet?23:24)>t.r)break;
     array<U,length> vals{};
     for(int j=0;j<(int)row.size();j++){
       auto &v=poly[j];U c=f[row[j]];
       for(int k=0;k<length;k++)vals[k]+=c*v[k];
     }
     for(int j:ix){
       U c=P-vals[j]%P;if(c==P)continue;
       auto &v=pivots[j];for(int k=0;k<length;k++)vals[k]+=c*v[k];
     }
     int first=0;while(first<length&&vals[first]%P==0)first++;
     if(first==length)continue;
     assert(!pivots[first][first]);U c=power(vals[first]%P,P-2);
     for(int k=0;k<length;k++)pivots[first][k]=vals[k]%P*c%P;
     ix.push_back(first);if(ix.size()==length)return length;
   }
 }
 return ix.size();
}
int main(int argc,char**argv){
 int h=atoi(argv[1]);init(24+h);loadfile(h);
 string line;getline(cin,line);
 vector<triple> input;triple t;
 while(cin>>t.e>>t.m>>t.q>>t.i>>t.j>>t.k){
    t.r=t.e*t.i+t.m*t.j;input.push_back(t);
 }
 #pragma omp parallel for schedule(dynamic)
 for(int id=0;id<(int)input.size();id++){
    auto T=input[id];auto F=evalf(T,24+h);
    int r=check(T,F);
    #pragma omp critical
    cout<<T.e<<" "<<T.m<<" "<<T.q<<" "<<T.r<<" "<<r<<endl;
 }
}
