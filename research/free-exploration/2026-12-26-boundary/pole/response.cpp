// Mixed response to two nilpotent time harmonics. No input energies.
#define SU2_HARMONIC_KERNEL_ONLY
#include "../bulk/route.cpp"

namespace {
// Modes are bit masks for the + and - marks; 3 contains both.
// Laurent variable x = 3 - omega. Only negative powers survive in mode 3.
using Terms=std::map<int,Q>;
using Jet=std::array<Terms,4>;
using Wave=std::unordered_map<State,Jet,StateHash>;

bool wide=false, paired=false;
int center=3;
int analytic_order=-1;

void bump(Terms &terms,int k,const Q &delta) {
    if(!delta) return;
    auto item=terms.try_emplace(k,delta);
    if(!item.second) {
        item.first->second+=delta;
        if(!item.first->second) terms.erase(item.first);
    }
}

void put(Terms &out,const Terms &in,const Q &scale) {
    for(const auto &[k,x]:in) bump(out,k,x*scale);
}

// Multiply by a single face times 1 + a exp(omega t) + b exp(-omega t).
void place(Jet &out,const Jet &in,const Q &scale,int marks) {
    for(int m=0;m<4;++m) {
        put(out[m],in[m],scale);
        if((marks&1) && !(m&1)) put(out[m|1],in[m],scale);
        if((marks&2) && !(m&2)) put(out[m|2],in[m],scale);
    }
}

void subtract(Jet &out,const Jet &p,const Jet &f) {
    for(int m=0;m<4;++m) for(int l=0;l<4;++l) {
        if((m&l) || p[m].empty() || f[l].empty()) continue;
        for(const auto &[k,x]:p[m]) for(const auto &[j,y]:f[l]) {
            if((m|l)==3 && j+k>analytic_order) continue;
            bump(out[m|l],k+j,-x*y);
        }
    }
}

void solve(Jet &rhs,int e,int j,int n) {
    require(e>0,"vacuum not removed");
    require(e!=12 || j%2,"unexpected plaquette at even order");
    for(int m=0;m<4;++m) {
        auto &terms=rhs[m];
        if(terms.empty()) continue;
        int sign=(m&1)-((m&2)>>1);
        int den=e+4*center*sign;
        int cap=analytic_order;
        if(m==0) cap=0;
        else if(sign && center) {
            int count=wide ? (n-j) : (n-j+int(m==1))/2;
            cap+=count;
        }
        if(!sign) {
            terms.erase(terms.upper_bound(cap),terms.end());
            for(auto &[k,c]:terms) {
                c*=4;
                c/=den;
            }
        } else if(den==0) {
            require(sign==-1,"pole direction");
            Terms shifted;
            for(auto &[k,c]:terms) if(k-1<=cap)
                shifted.emplace(k-1,std::move(c));
            terms.swap(shifted);
        } else {
            require(den>0,"nonphysical intermediate energy");
            Terms output;
            Q prev=0;
            auto it=terms.begin();
            for(int t=it->first;t<=cap;++t) {
                if(sign<0) prev=-prev;
                if(it!=terms.end() && it->first==t) {
                    prev+=it->second;
                    ++it;
                }
                if(prev) {
                    prev*=4;
                    prev/=den;
                    output.emplace(t,prev);
                }
            }
            terms.swap(output);
        }
    }
}

Jet calculate(const std::map<Word,int> &input,int n,const Word &a1={},const Word &a2={}) {
    std::vector<Word> kinds;
    std::vector<int> strides,counts;
    int length=1;
    for(const auto &[w,c]:input) {
        kinds.push_back(w);
        strides.push_back(length);
        counts.push_back(c);
        length*=c+1;
    }
    const int d=static_cast<int>(kinds.size());
    std::vector<Wave> waves(length);
    waves[0][State{}][0][0]=1;
    std::vector<std::vector<int>> exps(length,std::vector<int>(d));
    std::vector<std::pair<int,Jet>> pressure;
    static Cache cache;
    for(int a=1;a<length;++a) {
        auto &powers=exps[a];
        auto &rhs=waves[a];
        Counts left{};
        int order=0;
        for(int i=0;i<d;++i) {
            powers[i]=a/strides[i]%(counts[i]+1);
            order+=powers[i];
            for(char x:kinds[i]) left[edge(x)]+=counts[i]-powers[i];
        }
        for(int i=0;i<d;++i) if(powers[i]) {
            for(const auto &[m,x]:waves[a-strides[i]]) {
                Poly images;
                multiply(images,m,1,kinds[i],left,cache);
                int flags=paired ? int(kinds[i]==a1)+2*int(kinds[i]==a2) : 3;
                for(const auto &[v,c]:images) place(rhs[v],x,c,flags);
            }
        }
        Jet p;
        auto found=rhs.find(State{});
        if(found!=rhs.end()) {
            p=std::move(found->second);
            rhs.erase(found);
        }
        if(a==length-1) {
            require(rhs.empty(),"nonconstant final state");
            return p;
        }
        for(const auto &[b,c]:pressure) {
            bool subset=true;
            for(int i=0;i<d;++i) if(exps[b][i]>powers[i]) {subset=false; break;}
            if(!subset) continue;
            for(const auto &[m,x]:waves[a-b]) if(allowed(m,left)) subtract(rhs[m],c,x);
        }
        if(!p[0].empty() || !p[1].empty() || !p[2].empty() || !p[3].empty())
            pressure.emplace_back(a,std::move(p));
        for(auto &[m,x]:rhs) solve(x,degree(m),order,n);
    }
    throw std::runtime_error("empty list");
}
}

int main(int argc,char **argv) {
    for(int j=1;j<argc;++j) {
        std::string arg=argv[j];
        if(arg=="--wide") wide=true;
        else if(arg=="--pairs") paired=true;
        else if(arg=="--origin" && j+1<argc) {
            center=0;
            analytic_order=std::stoi(argv[++j]);
            require(analytic_order>=0 && analytic_order<=32,"origin truncation");
        } else throw std::runtime_error("usage: response [--wide] [--pairs | --origin n]");
    }
    int id,size,n;
    while(std::cin>>id) {
        require(bool(std::cin>>size>>n) && id>=0 && size==0 && n>0 && n<=14 && !(n%2),"bad item");
        std::map<Word,int> groups;
        std::vector<Word> ids;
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
            if(!groups[w]++) ids.push_back(w);
        }
        for(int t:total) require(t%2==0,"parity");
        if(paired) {
            require(center==3,"paired origin not requested");
            std::cout<<id;
            for(size_t i=0;i<ids.size();++i) for(size_t j=i;j<ids.size();++j) {
                if(i==j && groups[ids[i]]<2) continue;
                auto t=calculate(groups,n,ids[i],ids[j]);
                std::cout<<" "<<i<<" "<<j;
                for(int k=1;k<=n/2;++k) std::cout<<" "<<t[3][-k];
            }
            std::cout<<std::endl;
            continue;
        }
        auto out=calculate(groups,n);
        std::cout<<id<<" "<<out[0][0];
        if(center) {
            require(out[3].empty() || out[3].begin()->first>=-n/2,"pole order");
            for(int j=1;j<=n/2;++j) std::cout<<" "<<out[3][-j];
        } else {
            require(out[3][0]==n*(n-1)*out[0][0],"static response");
            for(int j=0;j<=analytic_order;++j) {
                require(!(j%2) || out[3][j]==0,"odd time moment");
                if(!(j%2)) std::cout<<" "<<out[3][j];
            }
        }
        std::cout<<std::endl;
    }
    return std::cin.eof()?0:2;
}
