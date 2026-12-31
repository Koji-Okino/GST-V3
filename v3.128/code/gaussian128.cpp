// Determinant evaluations only. The Python driver proves primality,
// checks roots and coefficient bounds, interpolates and combines residues.
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <array>
using namespace std;
using Word = uint32_t;
using Wide = uint64_t;
constexpr int n=84;
// A trailing entry starts below p and receives at most 83 additions
// of products below p^2. Pivot rows are reduced before multiplication.
static_assert(85*(Wide(1)<<56) < (Wide(1)<<63));
Word power(Word a,Word k,Word p){
    Wide r=1;
    while(k){if(k&1)r=r*a%p;k>>=1;a=Wide(a)*a%p;}
    return Word(r);
}
using Row = array<Wide,n>;
Word det(array<Row,n>& a,Word p){
    Wide res=1;
    for(int k=0;k<n;k++){
        int i=k;
        while(i<n&&a[i][k]%p==0)i++;
        if(i==n)return 0;
        if(i!=k){swap(a[k],a[i]);res=p-res;}
        Wide h=a[k][k]%p;
        res=res*h%p;
        Wide inv=power(Word(h),p-2,p);
        for(int j=k+1;j<n;j++)a[k][j]=(a[k][j]%p)*inv%p;
        for(int t=k+1;t<n;t++){
            Wide c=a[t][k]%p;
            if(!c)continue;
            c=p-c;
            for(int j=k+1;j<n;j++)a[t][j]+=c*a[k][j];
        }
    }
    return Word(res);
}
int main(int argc,char**argv){
    if(argc!=2)return 1;
    ifstream in(argv[1]);
    int size,L,limit;
    if(!(in>>size>>L>>limit)||size!=n||L<0||L>2000)return 2;
    array<array<int,n>,n> ind{};
    vector<vector<int>> unique(1);
    int i,j,m,l;
    int entries;
    if(!(in>>entries)||entries<1||entries>n*n)return 7;
    for(int e=0;e<entries;e++){
        if(!(in>>i>>j>>m>>l))return 8;
        if(i<0||i>=n||j<0||j>=n||m< -1||l< -1||max(m,l)>30||max(m,l)<0||ind[i][j]!=0)return 3;
        vector<int> coeff(2*(1+max(m,l)));
        for(int k=0;k<=m;k++)if(!(in>>coeff[2*k]))return 4;
        for(int k=0;k<=l;k++)if(!(in>>coeff[2*k+1]))return 5;
        for(auto c:coeff)if(c<=-(1<<20)||c>=(1<<20))return 9;
        int id=find(unique.begin(),unique.end(),coeff)-unique.begin();
        if(id==(int)unique.size())unique.push_back(coeff);
        ind[i][j]=id;
    }
    in>>ws;
    if(!in.eof())return 10;
    Word p,b;
    while(cin>>p>>b){
        if(p<=Word(L+1)||b>=p||p>=(1U<<28)||Wide(b)*b%p!=p-1)return 6;
        for(Word root: {b,p-b}){
            vector<vector<Word>> coeffs;
            for(auto &c:unique){
                vector<Word> row;
                for(int k=int(c.size())-2;k>=0;k-=2){
                    // Coefficients below 2^20 and roots below 2^28.
                    int64_t val=(int64_t(c[k])+int64_t(c[k+1])*int64_t(root))%int64_t(p);
                    if(val<0)val+=p;
                    row.push_back(Word(val));
                }
                coeffs.push_back(row);
            }
            vector<Word> vals(coeffs.size());
            array<Row,n> a;
            for(int h=0;h<=L+1;h++){
                for(int t=1;t<int(coeffs.size());t++){
                    // Horner step below (2001+1)*2^28.
                    Wide val=0;
                    for(Word c:coeffs[t])val=(h*val+c)%p;
                    vals[t]=Word(val);
                }
                for(int t=0;t<n;t++)
                    for(int j=0;j<n;j++)a[t][j]=vals[ind[t][j]];
                cout<<det(a,p)<<(h==L+1?'\n':' ');
            }
        }
        cout.flush();
    }
}
