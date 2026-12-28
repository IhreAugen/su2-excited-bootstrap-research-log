// Check the 2^3 face representatives without the kernel basis or orbit search.
// The histogram n is coded by placing n[i] one-bits before the i-th zero.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace {
using Mask=std::uint32_t;
using Key=std::uint64_t;
using Row=std::array<int,24>;
std::unordered_set<Key> unseen;
std::array<long,15> total;
std::array<Mask,24> boundary{},adj{};
std::vector<Row> group;
void require(bool cond,const char* msg){if(!cond)throw std::logic_error(msg);}
int bit(int a){return 4>>a;}
int edge(int i,int a){return 3*i+a;}
void init(){
    for(int i=0;i<8;++i)for(int k=0;k<3;++k){
        int a=(k+1)%3,b=(k+2)%3;
        for(int e:{edge(i,a),edge(i,b),edge(i^bit(b),a),edge(i^bit(a),b)})
            boundary[edge(i,k)]|=1u<<e;
    }
    for(int i=0;i<24;++i)for(int j=0;j<24;++j)
        if(boundary[i]&boundary[j])adj[i]|=1u<<j;
    std::array<int,3> order{0,1,2};
    do{
        for(int v=0;v<8;++v)for(int flip=0;flip<8;++flip){
            Row p{};
            for(int i=0;i<8;++i)for(int k=0;k<3;++k){
                int y=v;
                for(int d=0;d<3;++d){
                    bool translate=bool(i&bit(d))!=bool((flip&bit(d)) && k!=d);
                    if(translate)y^=bit(order[d]);
                }
                p[edge(i,k)]=edge(y,order[k]);
            }
            require(std::set<int>(p.begin(),p.end()).size()==24,"permutation");
            group.push_back(p);
        }
    }while(std::next_permutation(order.begin(),order.end()));
    require(std::set<Row>(group.begin(),group.end()).size()==384,"group");
}
Key index(const Row& counts){
    Key key=0;
    int t=0;
    for(int m:counts){
        key|=((Key(1)<<m)-1)<<t;
        t+=m+1;
    }
    return key;
}

void expand(){
    int n,s;
    while(std::cin>>n){
        require(n>=2&&n<=14&&bool(std::cin>>s),"order");
        std::vector<int> x(n);
        for(auto& v:x)require(std::cin>>v && v>=0 && v<24,"face");
        std::unordered_set<Key> orbit;
        for(auto& p:group){
            Row c{};
            for(int i:x)++c[p[i]];
            orbit.insert(index(c));
        }
        require(orbit.size()*s==384,"size");
        for(auto k:orbit) require(unseen.insert(k).second,"overlap");
    }
    require(std::cin.eof(),"trailing");
}
bool connected(Mask m){
    Mask left=m,stack=m&-m;
    while(stack){
        int i=__builtin_ctz(stack);
        left&=~(1u<<i);
        stack=left&(stack|adj[i]);
    }
    return left==0;
}
void visit(Row& c,Mask support,int first,int n){
    if(n>=2 && connected(support)){
        require(unseen.erase(index(c))==1,"missing");
        ++total.at(n);
    }
    if(n+2<=14)for(int i=first;i<24;++i){
        c[i]+=2;
        visit(c,support|(1u<<i),i,n+2);
        c[i]-=2;
    }
}
}
int main(){
    init();
    expand();
    int cycles=0;
    Mask m=0,b=0;
    for(Mask i=0;i<(1u<<24);++i){
        if(i){int e=__builtin_ctz(i);m^=1u<<e;b^=boundary[e];}
        if(b)continue;
        ++cycles;
        if(__builtin_popcount(m)>14)continue;
        Row c{};
        for(int j=0;j<24;++j)c[j]=(m>>j)&1u;
        visit(c,m,0,__builtin_popcount(m));
    }
    require(unseen.empty()&&cycles==1024,"extra orbits");
    for(int n=2;n<=14;++n)if(total[n])std::cout<<n<<" "<<total[n]<<"\n";
}
