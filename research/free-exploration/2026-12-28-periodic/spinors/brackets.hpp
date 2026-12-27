// Harmonic tensors on one or more SU(2) links, evaluated on rank-one matrices.
// Each slot has an independent two-component variable at each end of the link.
#pragma once
#include <gmpxx.h>
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <vector>
#include <unordered_map>
#include <map>
#include <stdexcept>
#include <iostream>

namespace spin {
using Q=mpq_class;
constexpr int Edges=60;
constexpr int Tag=128;
using Pair=std::uint16_t;   // 8 bits per end. Tag marks a new slot temporarily.
using Term=std::vector<Pair>;
using Profile=std::array<unsigned,Edges+1>;
using Face=std::array<int,4>;

inline void insist(bool ok,const char* message) {
    if(!ok)throw std::runtime_error(message);
}

inline int tail(int signed_link) { return 2*std::abs(signed_link)+(signed_link<0); }
inline int a(Pair p) { return p>>8; }
inline int b(Pair p) { return p&255; }
inline int link(int u) { return (u&127)>>1; }

inline int append(Term& z,int u,int v){
    if(u==v)return 0;
    if(u<v){z.push_back((u<<8)|v);return 1;}
    z.push_back((v<<8)|u);
    return -1;
}

struct Hash {
    std::size_t operator()(const Term& s) const {
        std::size_t h=0;
        for(Pair v:s)h=h*65537+v;
        return h;
    }
};

template<class T> using Series=std::unordered_map<Term,T,Hash>;
using Poly=Series<Q>;
using Steps=Series<long>;

template<class T> inline void sum(Series<T>& out,const Term& m,const T& x){
    if(x==0)return;
    auto [it,added]=out.try_emplace(m,x);
    if(!added){
        it->second+=x;
        if(!it->second)out.erase(it);
    }
}

inline Profile slots(const Term& p) {
    Profile t{},z{};
    for(auto w:p)for(int q:{a(w),b(w)}) {
        insist(q<Tag,"leftover tag");
        ++((q&1)?z:t)[link(q)];
    }
    insist(z==t,"unequal degrees");
    return t;
}

inline bool viable(const Term& p,const Profile& left){
    Profile t=slots(p);
    for(int j=1;j<=Edges;++j)if(t[j]>left[j])return false;
    return true;
}

inline int electric(const Term& p){
    int n=0;
    for(int t:slots(p))n+=t*(t+2);
    return n;
}

// Insert chi_p (no 1/2 yet). If a bit is in lower, mark both new slots
// on that edge. Otherwise identifying them with the old variables gives
// exactly the upper harmonic component.
inline int extend(Term& z,const Face& f,unsigned lower){
    int sign=1;
    for(int i=0;i<4;++i){
        int j=(i+1)%4;
        int u=tail(-f[i])+(((lower>>i)&1)?Tag:0);
        int v=tail(f[j])+(((lower>>j)&1)?Tag:0);
        sign*=append(z,u,v);
        if(f[i]<0)sign=-sign;
    }
    return sign;
}

// Sum epsilon_{ij} d/dx_i d/ds_j, where s is the new variable
// and x is the corresponding old end. [x,s] contributes 2;
// [x,u][s,v] contributes [u,v].
inline void contract(Steps& out,const Term& z,long coefficient,int end){
    int tag=end+Tag;
    int m=int(z.size()),hit=-1,other=-1;
    for(int i=0;i<m;++i)if(a(z[i])==tag || b(z[i])==tag){
        insist(hit<0,"two marked slots");
        hit=i;
        other=a(z[i])^b(z[i])^tag;
    }
    insist(hit>=0,"marked slot vanished");
    for(int i=0;i<m;++i)if(a(z[i])==end || b(z[i])==end){
        Term next;
        next.reserve(m-1);
        for(int j=0;j<m;++j)if(j!=i && j!=hit)next.push_back(z[j]);
        long c=coefficient;
        if(i==hit)c*=2; // end < tag in the sorted bracket
        else{
            int rem=a(z[i])^b(z[i])^end;
            if((a(z[i])==end)!=(a(z[hit])==tag))c=-c;
            c*=append(next,rem,other);
        }
        if(c){
            std::sort(next.begin(),next.end());
            sum(out,next,c);
        }
    }
}

// Product of the lowering factors per link. Total degree never exceeds
// the number of later insertions in a coefficient that returns to vacuum.
inline Poly project(const Term& m,const Face& f,const Profile& h,unsigned forced){
    unsigned live=0;
    for(int j=0;j<4;++j)if(h[std::abs(f[j])])live|=1u<<j;
    insist((forced&live)==forced,"forced spin zero");
    Poly result;
    for(unsigned lower=0;lower<16;++lower){
        if((lower&forced)!=forced || (lower&live)!=lower)continue;
        Term base=m;
        int sg=extend(base,f,lower);
        if(!sg)continue;
        std::sort(base.begin(),base.end());
        Steps current{{base,sg}};
        long den=2; // normalised trace
        for(int i=0;i<4 && !current.empty();++i)if(lower&(1u<<i)){
            int e=std::abs(f[i]),n=h[e];
            insist(n>=1 && n<=8,"degree limit");
            den*=n*(n+1);
            for(int p:{2*e,2*e+1}){
                Steps next;
                for(const auto& [z,c]:current)contract(next,z,c,p);
                current.swap(next);
            }
        }
        for(const auto& [z,c]:current){
            Q x(c,den);
            x.canonicalize();
            sum(result,z,x);
        }
    }
    return result;
}

struct Cache {
    std::map<Face,Series<Poly>> table;
    std::size_t stored=0;
    void multiply(Poly& result,const Term& z,const Q& x,const Face& f,const Profile& left) {
        auto h=slots(z);
        int mask=0;
        for(int i=0;i<4;++i){
            int e=std::abs(f[i]);
            if(left[e]+1<h[e])return;
            if(left[e]<h[e]+1)mask|=1<<i;
        }
        Term key=z;
        key.push_back(static_cast<Pair>(mask)); // codes below first physical label
        if(stored>=48000){table.clear();stored=0;}
        auto& memo=table[f];
        auto it=memo.find(key);
        if(it==memo.end()){
            ++stored;
            it=memo.emplace(std::move(key),project(z,f,h,mask)).first;
        }
        for(const auto& [v,c]:it->second)sum<Q>(result,v,c*x);
    }
};
}
