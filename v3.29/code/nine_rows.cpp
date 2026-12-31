// Check the full nine-row choices against the six-row score array.
#ifdef NDEBUG
#error "Keep assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <vector>
using namespace std;
struct Edge { int x,y,row,digit; };
struct Request { int column,p,q,h,t; };
struct Interval {
    int v,n;
    vector<int> heights;
    vector<Edge> edges;
    map<int,vector<Request>> requests;
};
int main(int argc,char **argv) {
    assert(argc==3);
    ifstream input(argv[1]);
    int keys,columns,count;input>>keys>>columns>>count;
    assert(input && keys==9 && columns==2547 && count==5);
    array<int,9> radix{},digits{};
    int settings=1;
    for(int &r:radix){input>>r;assert(r>0);settings*=r;}
    assert(settings==16384);
    array<int,6> projection{};
    int reduced_settings=1;
    for(int &p:projection){input>>p;assert(0<=p&&p<9);reduced_settings*=radix[p];}
    assert(reduced_settings==512);
    vector<Interval> intervals;
    set<int> seen_columns;
    for(int k=0;k<count;k++) {
        Interval g;int edges,requests;input>>g.v>>g.n>>edges>>requests;
        assert(g.n>0 && edges>0 && requests>0);
        g.heights.resize(g.n);
        for(int &h:g.heights)input>>h;
        g.edges.resize(edges);
        for(auto &e:g.edges){
            input>>e.x>>e.y>>e.row>>e.digit;
            assert(0<=e.x&&e.x<g.n&&0<=e.y&&e.y<g.n&&-1<=e.row&&e.row<9);
            assert(e.row<0 || (0<=e.digit&&e.digit<radix[e.row]));
        }
        const int H=*max_element(g.heights.begin(),g.heights.end());
        for(int j=0;j<requests;j++) {
            Request r;input>>r.column>>r.p>>r.q>>r.h>>r.t;
            assert(0<=r.column&&r.column<columns&&seen_columns.insert(r.column).second);
            assert(r.h==H-1&&g.heights.at(r.p)==H&&g.heights.at(r.q)==H);
            g.requests[r.q].push_back(r);
        }
        intervals.push_back(move(g));
    }
    assert(input && seen_columns.size()==2547);
    string extra;assert(!(input>>extra));
    ifstream bytes(argv[2],ios::binary);
    vector<unsigned char> scores((istreambuf_iterator<char>(bytes)),{});
    assert(scores.size()==size_t(512*columns));
    long long comparisons=0,searches=0;
    array<int,512> projections{};
    for(int word=0;word<settings;word++) {
        int number=word;
        for(int k=8;k>=0;k--){digits[k]=number%radix[k];number/=radix[k];}
        assert(number==0);
        int row=0;
        for(int p:projection)row=row*radix[p]+digits[p];
        projections[row]++;
        for(const auto &g:intervals) {
            // Select rules on the complete graph before applying any height filter.
            vector<vector<int>> adj(g.n);
            for(const auto &e:g.edges)
                if(e.row<0||digits[e.row]==e.digit)adj[e.x].push_back(e.y);
            for(const auto &entry:g.requests) {
                const int q=entry.first,h=entry.second.front().h;
                vector<int> distance(2*g.n,-1),queue;
                distance[2*q]=0;queue.push_back(2*q);
                for(size_t head=0;head<queue.size();head++) {
                    const int state=queue[head],x=state/2,hit=state%2;
                    assert(g.heights[x]>=h);
                    for(int y:adj[x]) {
                        if(g.heights[y]<h)continue;
                        const int next=2*y+(hit||g.heights[y]==h);
                        if(distance[next]<0){distance[next]=distance[state]+1;queue.push_back(next);}
                    }
                }
                for(const auto &r:entry.second) {
                    assert(r.h==h && distance[2*r.p+1]>=0);
                    const int score=41+r.t-distance[2*r.p+1];
                    if(score!=scores[row*columns+r.column]) {
                        cerr<<"Mismatch "<<word<<' '<<g.v<<' '<<r.p<<' '<<r.q<<'\n';
                        return 1;
                    }
                    comparisons++;
                }
                searches++;
            }
        }
    }
    for(int n:projections)assert(n==32);
    assert(comparisons==41730048);
    cout<<"PASS 16384 full nine-row settings; 32 extensions per six-row word\n";
    cout<<"PASS "<<searches<<" visited-level breadth-first searches\n";
    cout<<"PASS "<<comparisons<<" score comparisons; zero mismatches\n";
}
