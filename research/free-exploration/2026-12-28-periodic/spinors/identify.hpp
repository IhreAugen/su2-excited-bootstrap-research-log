// Compress only equivalent trace representatives in the earlier harmonic
// routing algorithm. Propagation and all traces are still in its original basis.
#pragma once
#define SU2_HARMONIC_KERNEL_ONLY
#include "../../2026-12-26-boundary/bulk/route.cpp"
#include <cstdint>

namespace {
// Canonicalize by incident endpoints of undirected joins. Allow the extra
// edge labels used in the original code to mark a new fundamental slot.
using Joins=std::vector<uint16_t>;
struct JHash {
    size_t operator()(const Joins& w) const {
        size_t v=0;
        for(auto x:w)v=v*257+x;
        return v;
    }
};

inline std::pair<Joins,int> symbol(const State& m){
    int sign=1;
    Joins seq;
    for(const auto& w:m){
        int n=int(w.size());
        for(int k=0;k<n;++k){
            char x=w[k],y=w[(k+1)%n];
            int u=2*edge(x)+(label(x)>0),v=2*edge(y)+(label(y)<0);
            require(u!=v && u<256 && v<256,"join");
            if(label(x)<0)sign=-sign;
            if(u>v){std::swap(u,v);sign=-sign;}
            seq.push_back((u<<8)|v);
        }
    }
    std::sort(seq.begin(),seq.end());
    return {std::move(seq),sign};
}

void condense(Poly& v){
    if(v.size()<2)return;
    // The first actual trace expression supplies a lift of each symbol.
    using Representative=std::pair<Poly::iterator,int>;
    std::unordered_map<Joins,Representative,JHash> seen;
    for(auto p=v.begin();p!=v.end();){
        auto [key,sign]=symbol(p->first);
        auto [q,entered]=seen.try_emplace(std::move(key),p,sign);
        if(entered){++p;continue;}
        auto [r,sg]=q->second;
        int d=int(r->first.size())-int(p->first.size());
        Q c=p->second;
        if(d>0)c<<=d;
        if(d<0)c>>=-d;
        if(sign==sg)r->second+=c;
        else r->second-=c;
        p=v.erase(p);
    }
    for(auto p=v.begin();p!=v.end();)
        if(!p->second)p=v.erase(p);else ++p;
}

// Same projection as route.cpp. Only the two calls to 'condense' are new.
void trace_product(Poly& out,const State& m,const Q& value,const Word& w,const Counts& left,Cache& cache){
    auto cnt=spins(m);
    int mask=0;
    Word tagged=w;
    for(int i=0;i<4;++i) {
        int e=edge(w[i]),n=cnt[e];
        if(left[e]<std::abs(n-1))return;
        if(left[e]<n+1)mask|=1<<i;
        if(n)tagged[i]=letter(label(w[i])<0?-e-MaxLabel:e+MaxLabel);
    }
    State k=m;
    k.push_back(w+static_cast<char>(mask));
    auto pos=cache.find(k);
    if(pos==cache.end()){
        auto base=m;
        base.push_back(tagged);
        Poly terms;
        emit(terms,std::move(base),1);
        for(int forced=1;forced>=0;--forced)for(int i=0;i<4;++i){
            int e=edge(w[i]);
            if(cnt[e]==0 || ((mask>>i)&1)!=forced)continue;
            Poly next;
            for(const auto& [s,x]:terms)project(next,s,x,e,cnt[e],!forced);
            condense(next);
            terms.swap(next);
        }
        if(cache.size()>48000)cache.clear();
        pos=cache.emplace(std::move(k),std::move(terms)).first;
    }
    for(const auto& [s,y]:pos->second)add(out,s,value*y);
}
}
