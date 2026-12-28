#pragma once
#ifdef MONOMIALS
#include "../pairing/monomials.hpp"
namespace spin { using Kernel=Coordinates; }
#else
#include "../pairing/metric.hpp"
namespace spin { using Kernel=BracketForm; }
#endif
#include "cut.hpp"
#include <deque>

namespace spin {
// A tensor product over vertices. The occupation and energy are redundant for speed.
constexpr int Vmax=34;
using Labels=std::array<unsigned char,Edges+1>;
using Symbol=std::uint16_t;
struct Vec {
    std::array<Symbol,Vmax> at{};
    Labels occ{};
    int energy=0;
    bool operator==(const Vec& y)const{return at==y.at;}
};
struct Vhash{
    size_t operator()(const Vec& v)const {
        size_t h=0;
        for(auto a:v.at)h=h*65537+a;
        return h;
    }
};
using Wave=std::unordered_map<Vec,Q,Vhash>;
inline void accumulate(Wave& v,const Vec& s,const Q& c){
    if(!c)return;
    auto [p,added]=v.try_emplace(s,c);
    if(!added){
        p->second+=c;
        if(!p->second)v.erase(p);
    }
}
inline bool keep(const Vec& v,const Profile& left){
    for(int i=1;i<=Edges;i++)if(v.occ[i]>left[i])return false;
    return true;
}
using Channel=std::vector<std::pair<Symbol,long>>;
struct Book{
    Normalize pl;
    std::array<int,Tag> where{};
    int vertices=0;
    Series<Symbol> keys;
    std::deque<Term> rows;
    std::unordered_map<unsigned,Channel> table;
    std::unordered_map<unsigned,Q> cuts;
    Kernel& metric;
    Symbol encode(const Term& t){
        insist(rows.size()<65535,"dictionary full");
        auto [it,fresh]=keys.try_emplace(t,rows.size());
        if(fresh)rows.push_back(t);
        return it->second;
    }
    explicit Book(const std::vector<Face>& faces,Kernel& m):pl(faces),metric(m){
        where.fill(-1);
        std::map<unsigned,int> code;
        for(const auto& f:faces){
            unsigned seen[Vmax]{};
            for(int i=0;i<4;++i){
                int u=tail(-f[i]),v=tail(f[(i+1)%4]);
                insist(pl.site[u]==pl.site[v],"join");
                int w=code.try_emplace(pl.site[u],code.size()).first->second;
                insist(w<Vmax&&!seen[w]++,"repeated corner");
                where[u]=where[v]=w;
            }
        }
        vertices=code.size();
        insist(encode({})==0,"zero");
    }
    Symbol combine(Symbol a,Symbol b){
        if(!a||!b)return a+b;
        Term t=rows[a];
        t.insert(t.end(),rows[b].begin(),rows[b].end());
        std::sort(t.begin(),t.end());
        return encode(t);
    }
    // The tagged ends provide the one basic bracket on this corner.
    const Channel& corner(Symbol old,int u,int v){
        unsigned k=(unsigned(old)<<16)|(u<<8)|v;
        auto it=table.find(k);
        if(it!=table.end())return it->second;
        Term t=rows[old];
        int sign=append(t,u,v);
        insist(sign,"equal ends");
        std::sort(t.begin(),t.end());
        Steps cur{{t,sign}};
        for(int end:{u,v})if(end>=Tag){
            Steps nxt;
            for(const auto& [s,c]:cur)contract(nxt,s,c,end-Tag);
            cur.swap(nxt);
        }
        Poly out;
        for(const auto& [s,c]:cur)pl.reduce(out,s,c);
        Channel values;
        for(const auto& [s,x]:out){
            insist(x.get_den()==1&&x.get_num().fits_slong_p(),"integral corner");
            values.emplace_back(encode(s),x.get_num().get_si());
        }
        return table.emplace(k,std::move(values)).first->second;
    }
    const Q& inner(Symbol a,Symbol b){
        if(a>b)std::swap(a,b);
        unsigned k=(unsigned(a)<<16)|b;
        auto it=cuts.find(k);
        if(it!=cuts.end())return it->second;
        Term both=rows[a];
        for(auto p:rows[b])both.push_back(p|0x8080);
#ifdef MONOMIALS
        // Preserve the order and the two colors in a smaller list of variables.
        int code[Tag]{},nslots=0;
        for(auto p:rows[a])code[spin::a(p)]=code[spin::b(p)]=1;
        for(int& t:code)if(t)t=++nslots;
        for(auto& p:both){
            int bit=spin::a(p)&Tag;
            p=((code[spin::a(p)%Tag]|bit)<<8)|(code[spin::b(p)%Tag]|bit);
        }
#endif
        return cuts.emplace(k,metric.endpoints(both)).first->second;
    }
    Q product(const Vec& a,const Vec& b){
        Q z=1;
        for(int i=0;i<vertices;++i)if(a.at[i]){
            z*=inner(a.at[i],b.at[i]);
            if(!z)return z;
        }
        // Let GMP reduce the full product of edge dimensions just once.
        unsigned long d=1;
        for(auto e:a.occ)if(e)insist(!__builtin_mul_overflow(d,1UL+e,&d),"dimension overflow");
        z/=d;
        return z;
    }
#ifdef VALIDATE
    void check(const Wave& wave) const {
        for(const auto& [s,c]:wave){
            Term both;
            for(int i=0;i<vertices;++i)for(auto p:rows.at(s.at[i])){
                insist(where[a(p)]==i && where[b(p)]==i,"location");
                both.push_back(p);
            }
            auto counts=slots(both);
            insist(c!=0 && electric(both)==s.energy,"term energy");
            for(int i=0;i<=Edges;++i)insist(s.occ[i]==counts[i],"label");
        }
    }
#endif
    // Every factor uses a disjoint alphabet of link ends.
    void times(Wave& v,const Wave& a,const Wave& b){
        for(const auto& [s,c]:a)for(const auto& [t,d]:b){
            Vec z=s;
            for(int i=0;i<vertices;++i)if(t.at[i])z.at[i]=combine(s.at[i],t.at[i]);
            for(int i=1;i<=Edges;++i)if(t.occ[i]){
                insist(!z.occ[i],"linked");
                z.occ[i]=t.occ[i];
            }
            z.energy+=t.energy;
            insist(v.try_emplace(z,c*d).second,"product");
        }
    }
    void multiply(Wave& v,const Vec& z,const Q& coeff,const Face& f,const Profile& left){
        int low=0,allowed=0,sign=1,loc[4];
        for(int j=0;j<4;++j){
            int e=std::abs(f[j]);
            unsigned n=z.occ[e];
            if(left[e]+1<n)return;
            if(f[j]<0)sign=-sign;
            if(n)allowed|=1<<j;
            if(left[e]<n+1)low|=1<<j;
            loc[j]=where[tail(-f[j])];
        }
        for(int mask=low;mask<16;++mask){
            if((mask&allowed)!=mask || (mask&low)!=low)continue;
            Vec y=z;
            long den=2;
            int pos[4];
            for(int j=0;j<4;++j){
                int e=std::abs(f[j]),n=z.occ[e];
                pos[j]=(mask>>j&1)?Tag:0;
                if(pos[j]){
                    insist(n>=1&&n<=8,"down");
                    den*=n*(n+1);y.energy-=2*n+1;
                    y.occ[e]--;
                }else{
                    insist(n<8,"up");
                    y.occ[e]++;y.energy+=2*n+3;
                }
            }
            const Channel* ch[4];
            bool zero=false;
            for(int j=0;j<4;++j){
                int k=(j+1)%4;
                ch[j]=&corner(y.at[loc[j]],tail(-f[j])+pos[j],tail(f[k])+pos[k]);
                if(ch[j]->empty()){zero=true;break;}
            }
            if(zero)continue;
            Q weight=coeff/den;
            for(auto [a,x]:*ch[0])for(auto [b,q]:*ch[1])for(auto [c,r]:*ch[2])for(auto [d,t]:*ch[3]){
                y.at[loc[0]]=a;y.at[loc[1]]=b;y.at[loc[2]]=c;y.at[loc[3]]=d;
                long u=sign;
                for(long g:{x,q,r,t})insist(!__builtin_mul_overflow(u,g,&u),"channel overflow");
                if(u==1)accumulate(v,y,weight);
                else accumulate(v,y,weight*u);
            }
        }
    }
};
}
