
// Census on the 2-period cube, adapted from ../recouple/count.cpp. No spatial quotient, nonbacktracking generator or
// recoupling graph is used. A simple binary circulation plus pairs of strands
// describes every admissible assignment exactly once.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {
using Mask=std::uint64_t;
using Spins=std::array<int,24>;
using Point=std::array<int,3>;
constexpr int limit=44;
constexpr int length=limit/3;
constexpr int offset[3]={4,2,1};
constexpr int side[3]={2,2,2};
int flags[24];
std::vector<std::pair<int,int>> incident[8];
std::array<std::set<Mask>,length+1> circuits;
std::array<std::unordered_set<Mask>,length+1> binary;
std::map<Point,std::pair<int,long long>> census;
std::map<std::array<int,6>,int> cache;

void visit(int root,int x,int used,Mask edges,int len){
    if(len==length)return;
    for(auto [y,e]:incident[x]){
        Mask bit=Mask(1)<<e;
        if(y<root || (bit&edges))continue;
        if(y==root)circuits[len+1].insert(edges|bit);
        else if(!(used>>y&1))visit(root,y,used|(1<<y),edges|bit,len+1);
    }
}

int singlets(std::array<int,6> legs){
    std::sort(legs.begin(),legs.end());
    if(cache.count(legs))return cache.at(legs);
    std::array<int,2*length+1> ways{};
    ways[0]=1;
    int last=0;
    for(int n:legs){
        std::array<int,2*length+1> add{};
        for(int j=0;j<=last;++j)
            for(int k=std::abs(n-j);k<=n+j;k+=2)add.at(k)+=ways[j];
        ways=add;
        last+=n;
    }
    return cache[legs]=ways[0];
}

void add_pairs(Spins& n,int first,int total,int h4,int sector){
    {
        long long dim=1;
        for(auto& star:incident){
            std::array<int,6> legs{};
            for(int i=0;i<6;++i)legs[i]=n[star.at(i).second];
            dim*=singlets(legs);
            if(!dim)break;
        }
        if(dim){
            auto& item=census[{sector,h4,total}];
            ++item.first;
            item.second+=dim;
        }
    }
    // Failed triangle inequalities at an intermediate step do not permit pruning.
    if(h4+8>limit)return;
    for(int e=first;e<24;++e){
        int newh=h4+8+4*n[e];
        if(newh>limit)continue;
        n[e]+=2;
        add_pairs(n,e,total+2,newh,sector);
        n[e]-=2;
    }
}
}
int main(){
    for(int e=0;e<24;++e){
        int x=e/3,d=e%3;
        bool crossing=(x/offset[d])%side[d]==side[d]-1;
        flags[e]=crossing?(1<<d):0;
        int y=x+offset[d]*(crossing?1-side[d]:1);
        incident[x].emplace_back(y,e);
        incident[y].emplace_back(x,e);
    }
    for(int v=0;v<8;++v)visit(v,v,1<<v,0,0);
    binary[0].insert(0);
    for(int k=0;k<=length;++k){
        for(int j=2;j<=k;++j)
            for(Mask a:circuits[j])for(Mask b:binary[k-j])
                if(!(a&b))binary[k].insert(a|b);
        for(Mask z:binary[k]){
            Spins n{};
            int sector=0;
            for(int e=0;e<24;++e)if(z>>e&1){
                ++n[e];
                sector^=flags[e];
            }
            if(sector)continue;
            add_pairs(n,0,k,3*k,sector);
        }
    }
    for(auto [x,v]:census)
        std::cout<<x[0]<<" "<<x[1]<<" "<<x[2]<<" "<<v.first<<" "<<v.second<<"\n";
}
