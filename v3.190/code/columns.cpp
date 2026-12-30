#include "moments.hpp"
int main(int argc,char**argv){
 int h=argc>1?atoi(argv[1]):16;
 init(24+h);
 VV keys[2][10];for(int l=0;l<2;l++)for(int e=6;e<=9;e++)keys[l][e]=matids(23+l,e,h);
 string line;getline(cin,line);
 vector<triple> input;triple t;
 while(cin>>t.e>>t.m>>t.q>>t.i>>t.j>>t.k){
    t.r=t.e*t.i+t.m*t.j;input.push_back(t);
 }
 vector<string> results(input.size());
 #pragma omp parallel for schedule(dynamic)
 for(int id=0;id<(int)input.size();id++){
    auto T=input[id];auto F=evalf(T,24+h);
    ostringstream o;o<<T.e<<" "<<T.m<<" "<<T.q<<" "<<T.r;
    for(int b=0;b<2;b++){
       auto &X=keys[b][min(T.e,9)];
       int r=rankmod(X,F,upper_bound(wt.begin(),wt.end(),T.r-23-b)-wt.begin());
       o<<" "<<r<<" "<<X[0].size();
    }
    results[id]=o.str();
 }
 for(auto &s:results)cout<<s<<"\n";
}
