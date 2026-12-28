#pragma once
#include "../straight/straight.hpp"
namespace spin {
struct Split{
    int n;
    std::array<int,18> adj{},off{};
    Split(const std::vector<Face>& faces,const std::vector<int>& jumps):n(int(faces.size())){
        insist(n<=17,"slots");
        for(int i=0;i<n;++i){
            off[i]=jumps[i];
            for(int j=0;j<n;++j)for(int a:faces[i])for(int b:faces[j])
                if(std::abs(a)==std::abs(b))adj[i]|=1<<j;
        }
    }
    int component(const std::vector<int>& w){
        int mask=0;
        for(int i=0;i<n;++i)if(w[i])mask|=1<<i;
        int first=mask&(-mask),seen=0;
        while(first){
            int j=__builtin_ctz(first);seen|=1<<j;
            first=(first|adj[j])&mask&~seen;
        }
        if(seen==mask)return 0;
        int k=0;
        for(int i=0;i<n;++i)if((seen>>i)&1)k+=w[i]*off[i];
        return k;
    }
};
}
