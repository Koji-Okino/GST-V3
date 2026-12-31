// Direct enumeration of the 15 weights, without using the recovery formula.
// Generate every plane as a primitive normal with entries in [-2,2] and one
// of the three absolute-sign orbits, then use remaining capacities in a DFS.
#include <array>
#include <algorithm>
#include <vector>
#include <set>
#include <iostream>
#include <numeric>
#include <sys/resource.h>
#include <stdexcept>
using namespace std;
using Row=array<int,15>;
using Five=array<int,5>;
int ix[5][5], mask[15], room[45];
vector<int> uses[15];
vector<Row> relabel;
set<Row> canonical;
Row w{};
void visit(int k,int sum) {
    if(k==5 && (sum>18 || sum<14))return;
    if(k==15){
        if(sum)return;
        for(const auto& r:relabel){
            bool smaller=false;
            for(int i=0;i<15;i++) if(w[r[i]]!=w[i]){
                smaller=(i<5)?(w[r[i]]>w[i]):(w[r[i]]<w[i]); break;
            }
            if(smaller)return;
        }
        canonical.insert(w);
        return;
    }
    int hi=sum;
    if(k<5) hi=min(hi,k?w[k-1]:5);
    for(int h:uses[k])hi=min(hi,room[h]);
    for(int j=0;j<=hi;j++){
        w[k]=j;
        for(int h:uses[k])room[h]-=j;
        visit(k+1,sum-j);
        for(int h:uses[k])room[h]+=j;
    }
}
int main(){
    rlimit lim{};
    if(getrlimit(RLIMIT_AS,&lim))throw runtime_error("limit");
    lim.rlim_cur=min<rlim_t>(lim.rlim_cur,27500000000ULL);
    if(setrlimit(RLIMIT_AS,&lim))throw runtime_error("limit");
    int n=5;
    for(int i=0;i<5;i++){
        mask[i]=1<<i;
        for(int j=i+1;j<5;j++){
            ix[i][j]=ix[j][i]=n;
            mask[n++]=(1<<i)|(1<<j);
        }
    }
    Five p{0,1,2,3,4};
    do{
        Row r{};
        for(int i=0;i<5;i++){
            r[i]=p[i];
            for(int j=i+1;j<5;j++)r[ix[i][j]]=ix[p[i]][p[j]];
        }
        relabel.push_back(r);
    }while(next_permutation(p.begin(),p.end()));
    int h=0;
    for(int a=0;a<3125;a++){
        int t=a; Five c{};
        for(int& z:c){z=t%5-2;t/=5;}
        Five sorted=c;sort(sorted.begin(),sorted.end());
        if(sorted==Five{-2,-1,1,1,1}){}
        else if((sorted==Five{-1,0,0,0,1} || sorted==Five{-1,-1,0,1,1})
              && *find_if(c.begin(),c.end(),[](int b){return b;})>0){}
        else continue;
        for(int i=0;i<15;i++){
            int val=0;
            for(int j=0;j<5;j++) if(mask[i]&(1<<j))val+=c[j];
            if(val==0)uses[i].push_back(h);
        }
        room[h++]=9;
    }
    if(h!=45)throw runtime_error("plane count");
    visit(0,19);
    for(const Row& r:canonical){
        for(int z:r)cout<<z;
        cout<<" ";
        for(int i=5;i<15;i++){
            int q=9;
            for(int j=0;j<15;j++)if(!(mask[i]&mask[j])||(mask[i]&mask[j])==mask[i])q-=r[j];
            cout<<q;
        }
        cout<<"\n";
    }
}
