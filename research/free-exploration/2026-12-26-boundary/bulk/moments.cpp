// Variational half-order computation in ordinary quaternion coordinates.
// Standard input matches feed.py. Uses neither top-spin routing nor its
// word normalizer. All scalar and matrix operations are rational (GMP).
#include <algorithm>
#include <array>
#include <cstdint>
#include <deque>
#include <functional>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Q=mpq_class;
using Word=std::string;
using Mask=std::uint64_t;
using Traces=std::vector<Word>;
using Poly=std::unordered_map<int,Q>; // interned ordinary monomial -> coefficient

void check(bool ok,const char *message) {
    if(!ok) throw std::runtime_error(message);
}

// Letters hold 2*edge + orientation.
char encode(int i) { return char(2*std::abs(i)+(i<0)); }
int site(char c) { return int(c)>>1; }
Word inv(const Word &w) {
    Word v;
    v.reserve(w.size());
    for(auto a=w.rbegin();a!=w.rend();++a) v+=char(*a^1);
    return v;
}

Word clean(const Word &a) {
    Word w;
    for(char c:a) {
        if(!w.empty() && w.back()==(c^1)) w.pop_back();
        else w+=c;
    }
    size_t i=0;
    while(2*i<w.size() && w[i]==(w[w.size()-i-1]^1)) ++i;
    if(i) w=w.substr(i,w.size()-2*i);
    Word best=w;
    for(auto v:{w,inv(w)}) {
        for(size_t j=0;j<v.size();++j) {
            if(v[j]<=best[0]) {
                Word alt=v.substr(j)+v.substr(0,j);
                if(alt<best) best=std::move(alt);
            }
        }
    }
    return best;
}

void insert(Traces &m,const Word &raw) {
    Word w=clean(raw);
    if(!w.empty()) m.insert(std::lower_bound(m.begin(),m.end(),w),std::move(w));
}

struct Slot {int a,i;};

// Euclidean contraction of a repeated link. The two slots are lexicographically ordered.
std::pair<int,Traces> contraction(const Traces &m,Slot s,Slot t) {
    const auto &u=m[s.a],&v=m[t.a];
    int i=s.i,j=t.i;
    bool match=u[i]==v[j];
    Traces b;
    for(int k=0;k<int(m.size());++k) if(k!=s.a && k!=t.a) b.push_back(m[k]);
    if(s.a!=t.a) {
        auto A=u.substr(i+1)+u.substr(0,i);
        auto B=v.substr(j+1)+v.substr(0,j);
        insert(b,A+(match?inv(B):B));
        return {1,std::move(b)};
    }
    auto A=u.substr(i+1,j-i-1);
    auto B=u.substr(j+1)+u.substr(0,i);
    if(match) {
        insert(b,A+inv(B));
        return {-2,std::move(b)};
    }
    insert(b,A);
    insert(b,B);
    return {4,std::move(b)};
}

struct Hash {
    size_t operator()(const Traces &m) const {
        size_t h=347;
        for(auto &w:m) h=h*65537+std::hash<Word>{}(w);
        return h;
    }
};

struct Term {
    Traces m;
    Mask active=0,odd=0;
    int n=0,d=0;
    explicit Term(Traces words):m(std::move(words)) {
        std::array<int,64> count{};
        for(auto &w:m) for(char c:w) {
            int e=site(c);
            active|=Mask(1)<<e;
            odd^=Mask(1)<<e;
            d+=2*count[e]+3;
            ++count[e];
            ++n;
        }
    }
};

std::vector<Slot> least(const Traces &m,Mask mask) {
    std::array<int,64> counts{};
    for(auto &w:m) for(char c:w) ++counts[site(c)];
    int index=0;
    for(int i=1;i<64;++i)
        if((mask>>i&1) && counts[i] && (!index || counts[i]<counts[index])) index=i;
    std::vector<Slot> group;
    group.reserve(counts[index]);
    for(int i=0;i<int(m.size());++i) for(int j=0;j<int(m[i].size());++j)
        if(site(m[i][j])==index) group.push_back({i,j});
    return group;
}

void add(Poly &p,int t,const Q &value) {
    if(value==0) return;
    auto r=p.try_emplace(t,value);
    if(!r.second) {
        r.first->second+=value;
        if(r.first->second==0) p.erase(r.first);
    }
}

void sum(Poly &p,const Poly &q,const Q &coef) {
    for(const auto &[m,a]:q) add(p,m,a*coef);
}

struct Node {
    std::vector<int> digits;
    Mask use=0,odd=0;
    int total=0;
    bool done=false;
    Q pressure=0;
    std::unordered_map<Mask,Poly> state,source;
    std::vector<int> parts;
};

class Solver {
    friend class OneSided;
    std::vector<Word> terms;
    std::vector<Mask> support;
    std::vector<int> stride;
    std::vector<Node> nodes;
    std::deque<Term> store;
    std::unordered_map<Traces,int,Hash> index;
    std::unordered_map<Traces,Q,Hash> moments;
    std::map<std::pair<int,Mask>,Poly> conditionals;
    int base,norminv;
    Mask fixed;

    int save(Traces m) {
        auto it=index.try_emplace(m,int(store.size()));
        if(it.second) store.emplace_back(std::move(m));
        return it.first->second;
    }

    Q mean(const Traces &m) {
        if(m.empty()) return 1;
        auto hit=moments.find(m);
        if(hit!=moments.end()) return hit->second;
        auto group=least(m,~Mask(0));
        check(group.size()>=2 && group.size()%2==0,"odd Haar argument");
        Q value=0;
        for(size_t j=1;j<group.size();++j) {
            auto [c,u]=contraction(m,group.front(),group[j]);
            value+=c*mean(u);
        }
        value/=group.size()+2;
        if(moments.size()>150000) moments.clear();
        moments.emplace(m,value);
        return value;
    }

    Q moment(int a,int b) {
        if(store[a].odd!=store[b].odd) return 0;
        Traces combined;
        auto &x=store[a].m,&y=store[b].m;
        std::merge(x.begin(),x.end(),y.begin(),y.end(),std::back_inserter(combined));
        return mean(combined);
    }

    Q inner(const Poly &a,const Poly &b) {
        Q total=0;
        for(auto &[u,x]:a) for(auto &[v,y]:b) {
            Q c=moment(u,v);
            if(c!=0) total+=c*x*y;
        }
        return total;
    }

    const Poly &integrate(int t,Mask mask) {
        mask&=store[t].active;
        auto r=conditionals.try_emplace({t,mask});
        Poly &out=r.first->second;
        if(!r.second) return out;
        if(!mask) out[t]=1;
        else if(!(store[t].odd&mask)) {
            const auto &m=store[t].m;
            auto sites=least(m,mask);
            for(size_t j=1;j<sites.size();++j) {
                auto [c,u]=contraction(m,sites.front(),sites[j]);
                Q w=c;
                w/=sites.size()+2;
                sum(out,integrate(save(std::move(u)),mask),w);
            }
        }
        return out;
    }

    // Solve (h-e0)u=b on the complement of the reference. Descend in
    // total degree, combining all incoming contractions before division.
    Poly inverse(const Poly &b) {
        int size=0;
        for(auto &[t,x]:b) size=std::max(size,store[t].n);
        std::vector<Poly> queue(size+1);
        for(auto &[t,x]:b) queue[store[t].n][t]=x;
        Poly out;
        Q projection=0;
        for(int m=size;m>=0;--m) for(auto &[t,x]:queue[m]) if(t!=base) {
            const auto &f=store[t];
            int d=f.d-store[base].d;
            check(d>0,"nonpositive diagonal");
            Q c=4*x/d;
            add(out,t,c);
            if(f.odd==store[base].odd) projection+=c*moment(t,base);
            std::array<std::vector<Slot>,64> seen;
            for(int i=0;i<int(f.m.size());++i) for(int j=0;j<int(f.m[i].size());++j) {
                auto &v=seen[site(f.m[i][j])];
                for(Slot first:v) {
                    auto [scale,p]=contraction(f.m,first,{i,j});
                    int u=save(std::move(p));
                    check(store[u].n<m,"triangular reduction");
                    add(queue[store[u].n],u,c*scale/2);
                }
                v.push_back({i,j});
            }
        }
        add(out,base,-norminv*projection);
        return out;
    }

    // All componentwise subindices, encoded by mixed-radix integers.
    const std::vector<int> &parts(int id) {
        Node &r=nodes[id];
        if(r.parts.empty()) {
            r.parts.push_back(0);
            for(size_t i=0;i<terms.size();++i) {
                int size=int(r.parts.size());
                for(int j=1;j<=r.digits[i];++j) for(int k=0;k<size;++k) {
                    int next=r.parts[k]+j*stride[i];
                    r.parts.push_back(next);
                }
            }
        }
        return r.parts;
    }

    const Poly &source(int id,Mask keep) {
        auto &m=nodes[id];
        auto put=m.source.try_emplace(keep);
        Poly &out=put.first->second;
        if(!put.second) return out;
        for(size_t i=0;i<terms.size();++i) if(m.digits[i]) {
            int a=id-stride[i];
            Mask before=fixed|(nodes[a].use&(keep|support[i]));
            for(const auto &[t,y]:state(a,before)) {
                auto f=store[t].m;
                f.insert(std::lower_bound(f.begin(),f.end(),terms[i]),terms[i]);
                int k=save(std::move(f));
                Mask gone=store[k].active&~keep;
                if(gone) sum(out,integrate(k,gone),y);
                else add(out,k,y);
            }
        }
        for(int d:parts(id)) if(d!=0 && d!=id && !nodes[d].odd) {
            const auto &p=pressure(d);
            if(p!=0) sum(out,state(id-d,fixed|(keep&nodes[id-d].use)),-p);
        }
        return out;
    }

    const Poly &state(int id,Mask keep) {
        auto item=nodes[id].state.try_emplace(keep);
        Poly &out=item.first->second;
        if(item.second) {
            if(!id) out[base]=1;
            else out=inverse(source(id,keep));
        }
        return out;
    }

    const Q &pressure(int id) {
        auto &m=nodes[id];
        if(m.done) return m.pressure;
        check(!m.odd && !(m.total%2),"non-neutral pressure");
        int half=m.total/2;
        Q p=0;
        for(int a:parts(id)) if(nodes[a].total==half) {
            int b=id-a;
            Mask keep=fixed|(nodes[a].use&nodes[b].use);
            if(keep) p+=inner(state(a,keep),source(b,keep));
        }
        for(int d:parts(id)) if(d!=0 && d!=id && !nodes[d].odd) {
            const auto &pref=pressure(d);
            if(pref==0) continue;
            for(int a:parts(id-d)) if(a!=0 && a!=id-d) {
                int b=id-d-a;
                if(nodes[a].total>=half || nodes[b].total>=half) continue;
                Mask keep=fixed|(nodes[a].use&nodes[b].use);
                if(keep) p-=pref*inner(state(a,keep),state(b,keep));
            }
        }
        m.pressure=p*norminv;
        m.done=true;
        return m.pressure;
    }

public:
    Q calculate(int length,const std::map<Word,int> &input) {
        Traces start;
        Word line;
        for(int i=1;i<=length;++i) line+=encode(i);
        insert(start,line);
        base=save(start);
        norminv=length?4:1;
        fixed=store[base].active;
        int count=1;
        for(const auto &[w,num]:input) {
            terms.push_back(w);
            stride.push_back(count);
            count*=num+1;
            Mask used=0;
            for(char x:w) used|=Mask(1)<<site(x);
            support.push_back(used);
        }
        nodes.resize(count);
        for(int id=0;id<count;++id) {
            Node &r=nodes[id];
            for(size_t i=0;i<terms.size();++i) {
                int radix=(i+1==stride.size()?count:stride[i+1])/stride[i];
                int v=id/stride[i]%radix;
                r.digits.push_back(v);
                r.total+=v;
                if(v) r.use|=support[i];
                if(v%2) r.odd^=support[i];
            }
        }
        return pressure(count-1);
    }
};
} // namespace

#ifndef SU2_MOMENT_KERNEL_ONLY
int main() {
    int id,length,n;
    while(std::cin>>id) {
        check(bool(std::cin>>length>>n) && id>=0 && length>=0 && length<=60
              && n>=2 && n<=14 && !(n%2),"record header");
        std::map<Word,int> input;
        for(int i=0;i<n;++i) {
            Word w;
            Mask used=0;
            for(int j=0;j<4;++j) {
                int e;
                check(bool(std::cin>>e) && e && e>=-60 && e<=60,"slot");
                Mask bit=Mask(1)<<std::abs(e);
                check(!(used&bit),"repeated edge");
                used|=bit;
                w+=encode(e);
            }
            ++input[clean(w)];
        }
        Solver solver;
        auto value=solver.calculate(length,input);
        std::cout<<id<<" "<<value<<std::endl;
    }
    return std::cin.eof()?0:2;
}
#endif
