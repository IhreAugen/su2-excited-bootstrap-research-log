// Separate the endpoint contractions into connected components of the two matchings.
#pragma once
#include "../spinors/brackets.hpp"
namespace spin {
template<class Inner> struct MetricByParts:Inner {
    Q pair(const Term& left,const Term& right,const Profile& label){
#ifdef WHOLE_WORD
        Term all=left;
        for(auto p:right)all.push_back(p|0x8080);
        Q w=this->endpoints(all);
#else
        constexpr int N=2*Edges+2;
        unsigned char parent[N],rank[N]{},part[N]{},count[N]{};
        auto root=[&](int v){
            while(parent[v]!=v) v=parent[v]=parent[parent[v]];
            return v;
        };
        for(int i=0;i<N;++i)parent[i]=i;
        for(const auto* side:{&left,&right})for(auto p:*side){
            int u=root(a(p)),v=root(b(p));
            parent[std::max(u,v)]=std::min(u,v);
        }
        int k=0;
        std::vector<Term> lists;
        for(int x=2;x<N;++x)if(label[x/2]){
            int u=root(x);
            if(x==u){
                part[x]=lists.size();
                lists.emplace_back();
            }else part[x]=part[u];
            rank[x]=++count[u];
            ++k;
        }
        insist(k>0,"empty product");
        for(int side=0;side<2;++side)for(auto p:(side?right:left)){
            int u=a(p),v=b(p);
            Pair t=(rank[u]<<8)|rank[v];
            if(side)t|=0x8080;
            lists[part[u]].push_back(t);
        }
        Q w=1;
        for(auto& z:lists){
            w*=this->endpoints(z);
            if(!w)return w;
        }
#endif
        for(int n:label)if(n)w/=n+1;
        return w;
    }
};
}
