// Local Pluecker relation on endpoint variables. Call only with no pending tags.
#pragma once
#include "../spinors/brackets.hpp"

namespace spin {
struct Normalize {
    unsigned char site[Tag];
    explicit Normalize(const std::vector<Face>& faces) {
        for(int i=0;i<Tag;++i)site[i]=i;
        // Recover exactly the endpoint identifications required by the given loops.
        for(auto f:faces)for(int i=0;i<4;++i){
            auto u=site[tail(-f[i])],v=site[tail(f[(i+1)%4])];
            if(u!=v)for(auto& x:site)if(x==u)x=v;
        }
    }

    void reduce(Poly& dest,const Term& z,const Q& count) const {
        int last[Tag]{};
        for(size_t j=0;j<z.size();++j){
            insist(b(z[j])<Tag && a(z[j])<b(z[j]),"unordered or tagged symbol");
            const int u=site[a(z[j])];
            insist(u==site[b(z[j])],"mismatched sites");
            if(last[u] && b(z[last[u]-1])>b(z[j])){
                auto i=last[u]-1;
                int f=a(z[i]),g=a(z[j]),h=b(z[j]),k=b(z[i]);
                insist(f<g&&g<h&&h<k,"adjacent inversion");
                // [fk][gh] = [fh][gk] - [fg][hk].
                Term m=z;
                m[i]=(f<<8)|h;
                m[j]=(g<<8)|k;
                std::sort(m.begin(),m.end());
                reduce(dest,m,count);
                m=z;
                m[i]=(f<<8)|g;
                m[j]=(h<<8)|k;
                std::sort(m.begin(),m.end());
                reduce(dest,m,-count);
                return;
            }
            last[u]=j+1;
        }
        sum(dest,z,count);
    }

    void solve(Poly& v) const {
        if(v.size()<10)return; // Skipping a small polynomial leaves it unchanged.
        Poly u;
        for(auto& [z,c]:v)reduce(u,z,c);
        v.swap(u);
    }
};
}
