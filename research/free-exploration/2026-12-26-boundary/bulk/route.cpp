// Exact linkwise top-spin recursion for the bulk and a straight line.
// Input rows: nonnegative integer id, collapsed line length (0 for vacuum),
// number of squares, then four signed labels for each square. C++17 and GMP.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cstdlib>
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
using State=std::vector<Word>;
constexpr int MaxLabel=60;
using Counts=std::array<int,MaxLabel+1>;

void require(bool success,const char *message) {
    if(!success) throw std::runtime_error(message);
}

// Signed directed edges as nonzero bytes, with 61..120 reserved for tags.
char letter(int x) { return static_cast<char>(128+x); }
int label(char x) { return static_cast<unsigned char>(x)-128; }
char flip(char x) { return letter(-label(x)); }
int edge(char x) { return std::abs(label(x)); }
Word reverse(const Word &w) {
    Word out;
    out.reserve(w.size());
    for(auto i=w.rbegin(); i!=w.rend(); ++i) out.push_back(flip(*i));
    return out;
}

// If adjacent inverse legs cancel, the projected tensor loses degree and
// has zero projection on the requested highest spins. No degree is dropped
// in a nonzero branch, including during the processing of tagged edges.
bool canonical(Word &w) {
    if(w.empty()) return true;
    const int n=static_cast<int>(w.size());
    int best=0;
    for(int i=0; i<n; ++i) {
        if(w[i]==flip(w[(i+1)%n])) return false;
        best=std::max(best,edge(w[i]));
    }
    Word result;
    for(int i=0; i<n; ++i) {
        if(edge(w[i])!=best) continue;
        Word candidate;
        candidate.reserve(n);
        if(label(w[i])<0)
            for(int k=0;k<n;++k) candidate.push_back(w[(i+k)%n]);
        else
            for(int k=0;k<n;++k) candidate.push_back(flip(w[(i+n-k)%n]));
        if(result.empty() || candidate<result) result=std::move(candidate);
    }
    w=std::move(result);
    return true;
}

struct StateHash {
    size_t operator()(const State &a) const {
        size_t h=a.size();
        for(const auto &w:a) h^=std::hash<Word>{}(w)+0x9e3779b9+(h<<6)+(h>>2);
        return h;
    }
};
using Poly=std::unordered_map<State,Q,StateHash>;

void add(Poly &out,const State &a,const Q &v) {
    if(v==0) return;
    auto p=out.try_emplace(a,v);
    if(!p.second) {
        p.first->second+=v;
        if(p.first->second==0) out.erase(p.first);
    }
}

void emit(Poly &out,State m,const Q &v,Word a={},Word b={}) {
    for(auto &w:m) if(!canonical(w)) return;
    if(!canonical(a) || !canonical(b)) return;
    if(!a.empty()) m.push_back(std::move(a));
    if(!b.empty()) m.push_back(std::move(b));
    std::sort(m.begin(),m.end());
    add(out,m,v);
}

Counts spins(const State &m) {
    Counts result{};
    for(const auto &w:m) for(char x:w) ++result[edge(x)];
    return result;
}

int degree(const State &m) {
    int out=0;
    Counts n{};
    for(const auto &w:m) for(char x:w) {
        const int a=edge(x);
        out+=3+2*n[a];
        ++n[a];
    }
    return out;
}

struct Slot {int i,p; bool tagged;};
Word after(const Word &a,int i) {return a.substr(i+1)+a.substr(0,i);}

void project(Poly &out,const State &m,const Q &v,int e,int l,bool keep_upper) {
    State t=m;
    std::vector<Slot> slots;
    for(int i=0;i<int(m.size());++i) for(int j=0;j<int(m[i].size());++j) {
        const char x=m[i][j];
        bool tagged=edge(x)==e+MaxLabel;
        if(tagged || edge(x)==e) {
            slots.push_back({i,j,tagged});
            if(tagged) t[i][j]=letter(label(x)>0 ? e : -e);
        }
    }
    require(int(slots.size())==l+1,"lost slots");
    if(keep_upper) {
        emit(out,t,v);
    }
    // Coordinate times a degree-l harmonic on S^3. One new-old
    // contraction or a trace correction between two old legs.
    Q mixed=v/(2*(l+1)),old=-mixed/l;
    for(int h=0;h<l;++h) for(int k=h+1;k<=l;++k) {
        auto s=slots[h],r=slots[k];
        int i=s.i,j=r.i,a=s.p,b=r.p;
        const Word &x=t[i], &y=t[j];
        const bool same=x[a]==y[b];
        const Q &c=(s.tagged || r.tagged) ? mixed : old;
        State rest;
        rest.reserve(m.size()+1);
        for(int z=0;z<int(t.size());++z) if(z!=i && z!=j) rest.push_back(t[z]);
        if(i!=j) {
            auto A=after(x,a),B=after(y,b);
            emit(out,std::move(rest),c,A+(same?reverse(B):B));
        } else {
            auto A=x.substr(a+1,b-a-1),B=x.substr(b+1)+x.substr(0,a);
            if(same) emit(out,std::move(rest),-2*c,reverse(A)+B);
            else emit(out,std::move(rest),4*c,A,B);
        }
    }
}

using Cache=std::unordered_map<State,Poly,StateHash>;

void multiply(Poly &out,const State &m,const Q &value,const Word &w,
              const Counts &left,Cache &cache) {
    const Counts cnt=spins(m);
    int mask=0;
    Word tagged=w;
    for(int i=0;i<4;++i) {
        int e=edge(w[i]),l=cnt[e];
        if(left[e]<std::abs(l-1)) return;
        if(left[e]<l+1) mask|=1<<i;
        if(l) tagged[i]=letter(label(w[i])>0 ? e+MaxLabel : -e-MaxLabel);
    }
    State k=m;
    k.push_back(w+static_cast<char>(mask));
    auto it=cache.find(k);
    if(it==cache.end()) {
        State base=m;
        base.push_back(tagged);
        Poly terms;
        emit(terms,std::move(base),1);
        // First project forced lower channels, then the unrestricted ones.
        for(int forced=1;forced>=0;--forced) for(int i=0;i<4;++i) {
            int e=edge(w[i]);
            if(cnt[e]==0 || ((mask>>i)&1)!=forced) continue;
            Poly next;
            for(const auto &[a,x]:terms) project(next,a,x,e,cnt[e],!forced);
            terms.swap(next);
        }
        if(cache.size()>50000) cache.clear();
        it=cache.emplace(std::move(k),std::move(terms)).first;
    }
    for(const auto &[t,y]:it->second) add(out,t,y*value);
}

bool allowed(const State &state,const Counts &left) {
    Counts rem=left;
    for(const auto &w:state) for(char x:w) if(--rem[edge(x)]<0) return false;
    return true;
}

#ifndef SU2_HARMONIC_KERNEL_ONLY
Q evaluate(int size,const std::map<Word,int> &input) {
    State line;
    if(size) {
        Word w;
        for(int e=1;e<=size;++e) w.push_back(letter(e));
        require(canonical(w),"line");
        line.push_back(w);
    }
    int e0=degree(line);
    std::vector<Word> kinds;
    std::vector<int> strides,counts;
    int length=1;
    for(const auto &[w,c]:input) {
        kinds.push_back(w);
        strides.push_back(length);
        counts.push_back(c);
        length*=c+1;
    }
    const int d=int(kinds.size());
    // Mixed-radix index for a submultiset. Subtraction has no borrow
    // after a componentwise containment check.
    std::vector<Poly> states(length);
    states[0].emplace(line,Q(1));
    std::vector<std::vector<int>> exps(length,std::vector<int>(d));
    std::vector<std::pair<int,Q>> pressure;
    static Cache cache;
    for(int a=1;a<length;++a) {
        auto &powers=exps[a];
        auto &rhs=states[a];
        Counts left=spins(line);
        for(int i=0;i<d;++i) {
            powers[i]=a/strides[i]%(counts[i]+1);
            for(char x:kinds[i]) left[edge(x)]+=counts[i]-powers[i];
        }
        for(int i=0;i<d;++i) if(powers[i]) {
            for(const auto &[m,x]:states[a-strides[i]])
                multiply(rhs,m,x,kinds[i],left,cache);
        }
        Q p;
        auto found=rhs.find(line);
        if(found!=rhs.end()) {
            p=found->second;
            rhs.erase(found);
        }
        if(a==length-1) {
            require(rhs.empty(),"incompatible final state");
            return p;
        }
        for(const auto &[b,c]:pressure) {
            bool subset=true;
            for(int i=0;i<d;++i) if(exps[b][i]>powers[i]) {subset=false; break;}
            if(!subset) continue;
            for(const auto &[m,x]:states[a-b])
                if(allowed(m,left)) add(rhs,m,-c*x);
        }
        if(p!=0) pressure.emplace_back(a,p);
        for(auto &[m,x]:rhs) {
            const int gap=degree(m)-e0;
            require(gap>0,"low state outside reference");
            x*=4;
            x/=gap;
        }
    }
    throw std::runtime_error("empty input");
}
#endif
} // namespace

#ifndef SU2_HARMONIC_KERNEL_ONLY
int main() {
    int id,size,n;
    while(std::cin>>id) {
        require(bool(std::cin>>size>>n) && id>=0 && size>=0 && size<=MaxLabel &&
                n>0 && n<=14,"bad item");
        std::map<Word,int> groups;
        Counts total{};
        for(int j=0;j<n;++j) {
            Word w;
            Counts seen{};
            for(int k=0;k<4;++k) {
                int e;
                require(bool(std::cin>>e) && e>=-MaxLabel && e<=MaxLabel &&
                        e!=0 && !seen[std::abs(e)]++,"bad label");
                w.push_back(letter(e));
                ++total[std::abs(e)];
            }
            require(canonical(w),"square");
            ++groups[w];
        }
        for(int t:total) require(t%2==0,"parity");
        auto p=evaluate(size,groups);
        std::cout<<id<<" "<<p<<std::endl;
    }
    return std::cin.eof()?0:2;
}
#endif
