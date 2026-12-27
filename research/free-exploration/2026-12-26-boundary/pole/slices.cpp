// Independent checks of the anchored columns via the *ordinary* vacuum and
// its product with a marked column. No logarithm, Gamma or graph feedback.
#define SU2_MOMENT_KERNEL_ONLY
#include "../bulk/moments.cpp"
#include <iterator>
#include <numeric>

namespace {
using Counts=std::array<int,32>;
using Bases=std::map<Counts,Poly>;

struct Vacuum { Poly phi; Q pressure=0; };
struct Mark { Poly y,x,source; };

struct Model {
    std::vector<std::pair<int,int>> ends{{0,0}};
    std::deque<Term> terms;
    std::unordered_map<Traces,int,Hash> lookup;
    std::unordered_map<Traces,Q,Hash> moments;
    std::map<int,Poly> harmonic;
    std::vector<int> face,cap,stride;
    std::map<int,Vacuum> reference;
    std::map<int,Mark> marked;
    int start=-1;

    int intern(Traces u) {
        auto it=lookup.try_emplace(u,int(terms.size()));
        if(it.second) terms.emplace_back(std::move(u));
        return it.first->second;
    }

    Q haar(const Traces &m) {
        if(m.empty()) return 1;
        auto h=moments.find(m);
        if(h!=moments.end()) return h->second;
        auto a=least(m,~Mask(0));
        if(a.size()%2) return 0;
        Q val=0;
        for(size_t j=1;j<a.size();++j) {
            auto [c,w]=contraction(m,a[0],a[j]);
            val+=c*haar(w);
        }
        val/=a.size()+2;
        moments.emplace(m,val);
        return val;
    }

    Traces join(int m,int n) const {
        Traces z;
        const auto &a=terms[m].m,&b=terms[n].m;
        std::merge(a.begin(),a.end(),b.begin(),b.end(),std::back_inserter(z));
        return z;
    }

    void accumulate(Poly &out,const Poly &f,const Poly &g) {
        for(const auto &[a,x]:f) for(const auto &[b,y]:g)
            add(out,intern(join(a,b)),x*y);
    }

    // Remove all components of lower total kinetic energy from a monomial.
    // Terms are in ordinary coordinates, so contractions are summed directly.
    const Poly &top(int id) {
        auto hit=harmonic.try_emplace(id);
        auto &out=hit.first->second;
        if(!hit.second) return out;
        const int N=terms[id].n,D=terms[id].d;
        std::vector<Poly> levels(N+1);
        levels[N][id]=1;
        for(int n=N;n>=0;--n) for(const auto &[t,x]:levels[n]) {
            const Term &f=terms[t];
            Q z=x;
            if(t!=id) {
                check(D>f.d,"triangular projector");
                z/=(D-f.d);
            }
            add(out,t,z);
            std::array<std::vector<Slot>,32> seen;
            for(int a=0;a<int(f.m.size());++a) for(int i=0;i<int(f.m[a].size());++i) {
                auto &list=seen[site(f.m[a][i])];
                for(Slot s:list) {
                    auto [c,w]=contraction(f.m,s,{a,i});
                    int b=intern(std::move(w));
                    check(terms[b].n<n,"degree");
                    add(levels[terms[b].n],b,-2*c*z);
                }
                list.push_back({a,i});
            }
        }
        return out;
    }

    struct Pieces {Poly low,hi; Bases symbol;};

    Pieces decompose(const Poly &f,int threshold,bool divide,bool record=false) {
        int nmax=0;
        for(const auto &[t,x]:f) nmax=std::max(nmax,terms[t].n);
        std::vector<Poly> queue(nmax+1);
        for(const auto &[t,x]:f) queue[terms[t].n][t]=x;
        Pieces p;
        for(int n=nmax;n>=0;--n) for(const auto &[t,x]:queue[n]) {
            const auto &v=terms[t];
            check(!v.d || v.d==12 || v.d>=18,"forbidden energy");
            bool high=v.d>threshold;
            Q y=x;
            if(high && divide) y=4*x/(v.d-threshold);
            for(const auto &[b,z]:top(t)) {
                add(high?p.hi:p.low,b,y*z);
                if(b!=t) add(queue[terms[b].n],b,-x*z);
            }
            if(high && record) {
                Counts spin{};
                for(auto &w:v.m) for(char c:w) ++spin[site(c)];
                add(p.symbol[spin],t,y);
            }
        }
        return p;
    }

    template<class Op> void subindices(int id,Op op) const {
        for(int a=id;a>0;--a) {
            bool good=true;
            for(int i=int(cap.size())-1;i>=0;--i)
                if(a/stride[i]%(cap[i]+1)>id/stride[i]%(cap[i]+1)) {good=false;break;}
            if(good) op(a,id-a);
        }
    }

    const Vacuum &ground(int id) {
        auto [it,fresh]=reference.try_emplace(id);
        auto &v=it->second;
        if(!fresh) return v;
        if(!id) {v.phi[0]=1;return v;}
        Poly b;
        for(size_t i=0;i<cap.size();++i) if(id/stride[i]%(cap[i]+1))
            accumulate(b,Poly{{face[i],1}},ground(id-stride[i]).phi);
        subindices(id,[&](int a,int j) {
            if(j) sum(b,ground(j).phi,-ground(a).pressure);
        });
        auto c=decompose(b,0,true);
        v.phi=std::move(c.hi);
        v.pressure=c.low[0];
        check(c.low.size()==1,"nonconstant ground projection");
        return v;
    }

    const Mark &solve(int id) {
        auto [it,fresh]=marked.try_emplace(id);
        auto &v=it->second;
        if(!fresh) return v;
        if(!id) {v.y[start]=v.x[start]=1;return v;}
        Poly b,m;
        for(size_t i=0;i<cap.size();++i) if(id/stride[i]%(cap[i]+1))
            accumulate(b,Poly{{face[i],1}},solve(id-stride[i]).x);
        subindices(id,[&](int a,int j) {
            const auto &w=ground(a);
            const auto &y=solve(j);
            accumulate(m,w.phi,y.y);
            accumulate(b,w.phi,y.source);
            sum(b,y.x,-w.pressure);
        });
        auto forcing=decompose(b,12,true);
        auto prior=decompose(m,12,false);
        v.x=forcing.hi;
        sum(v.x,prior.low,1);
        v.y=forcing.hi;
        sum(v.y,prior.hi,-1);
        sum(v.source,forcing.low,-1);
        add(v.source,0,-3*prior.low[0]);
        return v;
    }

    // Character weight multiplicity at zero minus that at doubled weight two.
    long dimension(const std::vector<int> &legs) const {
        std::map<int,long> f{{0,1}};
        for(int n:legs) {
            std::map<int,long> t;
            for(auto [k,v]:f) for(int j=-n;j<=n;j+=2) t[k+j]+=v;
            f.swap(t);
        }
        return f[0]-f[2];
    }

    Q cost(const Poly &p) {
        auto bands=decompose(p,12,false,true);
        check(bands.low.empty(),"low leakage");
        Q total=0;
        for(auto &[s,u]:bands.symbol) {
            Q norm=0;
            for(auto &[a,x]:u) for(auto &[b,y]:u)
                for(auto &[j,z]:top(a)) norm+=x*y*z*haar(join(j,b));
            check(norm>=0,"negative block");
            if(!norm) continue;
            std::map<int,std::vector<int>> legs;
            long D=1,largest=1;
            int E=0;
            for(size_t j=1;j<ends.size();++j) if(s[j]) {
                E+=s[j]*(s[j]+2);
                D*=s[j]+1;
                legs[ends[j].first].push_back(s[j]);
                legs[ends[j].second].push_back(s[j]);
            }
            mpz_class factor=D;
            for(const auto &[v,l]:legs) {
                long d=dimension(l);
                check(d>0,"vertex multiplicity");
                largest=std::max(largest,d);
                factor*=d;
            }
            norm*=factor/largest;
            mpz_class a=norm.get_num(),b=norm.get_den(),scale("100000000000000");
            mpz_class root=sqrt(mpz_class(a*scale*scale/b));
            if(root*root*b<a*scale*scale) ++root;
            Q cap0=Q(root)/scale;
            if(mpz_perfect_square_p(a.get_mpz_t()) && mpz_perfect_square_p(b.get_mpz_t()))
                cap0=Q(sqrt(a))/sqrt(b);
            check(cap0*cap0>=norm,"rounding");
            total+=E*cap0/24;
        }
        return total;
    }

    Q calculate(int n,int links,int k) {
        check(intern({})==0 && links>0 && links<32,"index");
        for(int i=0;i<links;++i) {
            int a,b;
            check(bool(std::cin>>a>>b) && a!=b,"endpoints");
            ends.emplace_back(a,b);
        }
        int radix=1,amount=0;
        for(int i=0;i<k;++i) {
            int m;
            check(bool(std::cin>>m) && m>0 && m<=6,"count");
            cap.push_back(m);
            amount+=m;
            stride.push_back(radix);
            radix*=m+1;
            Word w;
            for(int j=0;j<4;++j) {
                int x;
                check(bool(std::cin>>x) && x && std::abs(x)<=links,"label");
                w+=encode(x);
            }
            face.push_back(intern({clean(w)}));
        }
        check(amount==n+1,"degree");
        if(n==0) return 1;
        Q result=0;
        for(int i=0;i<k;++i) {
            start=face[i];
            marked.clear();
            result+=cost(solve(radix-1-stride[i]).y);
        }
        return result;
    }
};
}

int main() {
    std::map<int,Q> roots,budget;
    std::map<int,long> count;
    int n,e,k;
    Q weight;
    while(std::cin>>n>>weight>>e>>k) {
        check(n>=0 && n<=5 && k>0 && k<=n+1 && weight>0,"input");
        Model m;
        budget[n]+=weight*m.calculate(n,e,k);
        roots[n]+=weight*k;
        ++count[n];
    }
    check(std::cin.eof() && count.size(),"end");
    for(auto [j,total]:budget) {
        mpz_class A=total.get_num()*1000000,B=total.get_den();
        Q cap0=Q(mpz_class((A+B-1)/B))/1000000;
        std::cout<<j<<" "<<count[j]<<" "<<roots[j]<<" "<<cap0<<"\n";
    }
}
