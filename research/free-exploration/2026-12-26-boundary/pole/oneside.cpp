// Independent unnormalized, one-sided resolvent in ordinary quaternion coordinates.
#define SU2_MOMENT_KERNEL_ONLY
#include "../bulk/moments.cpp"
#include <iterator>

namespace {
using Coeff=std::map<int,Q>;
using Key=std::pair<int,Mask>;
using Field=std::unordered_map<int,Coeff>;

void add_series(Coeff &out,const Coeff &src,const Q &factor) {
    for(const auto &[k,c]:src) if(c!=0) out[k]+=factor*c;
}

class OneSided {
    Solver model;
    int center,end,n;
    int lhs_mark=-1,rhs_mark=-1;
    std::map<std::pair<int,Key>,Poly> pushes;
    std::map<Key,Field> phi;
    std::map<int,Coeff> answer;
    std::map<int,Q> norm;

    // Strict future states of this multidegree can only lower a Laurent
    // power at four odd links. A pressure jump can be refined to single steps.
    std::vector<int> future;

    bool resonant(int id) const {
        return __builtin_popcountll(model.nodes[id].odd)==4;
    }

    void limits() {
        int last=int(model.nodes.size())-1;
        future.assign(last+1,0);
        for(int id=last-1;id>=0;--id) {
            for(size_t i=0;i<model.stride.size();++i)
                if(model.nodes[id].digits[i]<model.nodes[last].digits[i]) {
                    int next=id+model.stride[i];
                    future[id]=std::max(future[id],future[next]+int(resonant(next)));
                }
        }
    }

    // Inverse of h - center + x. No vacuum projection. Constants, including
    // the ground pole when center=0, must stay in the right hand side.
    Field inverse(Field raw,int index) {
        int cap=future.empty()?n-model.nodes[index].total+end:future[index]-1;
        int extra=future.empty() || resonant(index);
        int size=0;
        for(auto &[id,c]:raw) size=std::max(size,model.store[id].n);
        std::vector<Field> todo(size+1);
        for(auto &[id,c]:raw) todo[model.store[id].n][id]=std::move(c);
        Field output;
        for(int length=size;length>=0;--length) {
            for(const auto &[id,b]:todo[length]) if(!b.empty()) {
                auto &f=model.store[id];
                int den=f.d-4*center;
                check(future.empty() || f.odd==model.nodes[index].odd,"wrong parity");
                Coeff series;
                if(!den) {
                    for(auto &[k,x]:b) if(x && k-1<=cap)
                        series.emplace(k-1,x);
                } else {
                    // Retain one more Taylor term in the triangular solve:
                    // a later contraction can lower the diagonal to resonance.
                    Q prev=0;
                    auto q=b.begin();
                    for(int k=q->first;k<=cap+extra;++k) {
                        Q a=-prev;
                        if(q!=b.end() && q->first==k) {
                            a+=q->second;
                            ++q;
                        }
                        prev=(4*a)/den;
                        if(prev) series.emplace(k,prev);
                    }
                }
                std::array<std::vector<Slot>,64> slots;
                for(int i=0;i<int(f.m.size());++i) for(int j=0;j<int(f.m[i].size());++j) {
                    auto &seen=slots[site(f.m[i][j])];
                    for(auto a:seen) {
                        check(den!=0,"resonant term has a lower contraction");
                        auto [factor,traces]=contraction(f.m,a,{i,j});
                        int t=model.save(std::move(traces));
                        check(model.store[t].n<length,"strict contraction");
                        add_series(todo[model.store[t].n][t],series,Q(factor)/2);
                    }
                    seen.push_back({i,j});
                }
                series.erase(series.upper_bound(cap),series.end());
                if(!series.empty()) output[id]=std::move(series);
            }
        }
        return output;
    }

    const Poly &push(int id,Mask keep,int mark) {
        auto found=pushes.try_emplace(std::make_pair(mark,Key(id,keep)));
        Poly &out=found.first->second;
        if(!found.second || !id) return out;
        const auto &node=model.nodes[id];
        for(size_t i=0;i<model.terms.size();++i) if(node.digits[i]) {
            if(mark>=0 && mark!=int(i)) continue;
            int a=id-model.stride[i];
            Mask before=model.nodes[a].use&(keep|model.support[i]);
            for(auto &[t,x]:model.state(a,before)) {
                auto w=model.store[t].m;
                insert(w,model.terms[i]);
                int v=model.save(std::move(w));
                sum(out,model.integrate(v,~keep),x);
            }
        }
        return out;
    }

    // Phi = (H+p-center+x)^(-1) V psi, with psi normalized to unit Haar mean.
    const Field &solve(int id,Mask keep) {
        auto found=phi.try_emplace(Key(id,keep));
        Field &out=found.first->second;
        if(!found.second || !id) return out;
        Field raw;
        for(auto &[v,x]:push(id,keep,rhs_mark)) raw[v][0]+=x;
        auto &node=model.nodes[id];
        for(size_t i=0;i<model.terms.size();++i) if(node.digits[i]) {
            int a=id-model.stride[i];
            Mask before=model.nodes[a].use&(keep|model.support[i]);
            for(const auto &[t,series]:solve(a,before)) {
                auto w=model.store[t].m;
                insert(w,model.terms[i]);
                int v=model.save(std::move(w));
                for(const auto &[u,z]:model.integrate(v,~keep))
                    add_series(raw[u],series,z);
            }
        }
        for(int a:model.parts(id)) if(a && a!=id && !model.nodes[a].odd) {
            auto p=model.pressure(a);
            if(!p) continue;
            for(const auto &[t,s]:solve(id-a,model.nodes[id-a].use&keep))
                add_series(raw[t],s,-p);
        }
        out=inverse(std::move(raw),id);
        return out;
    }

    Q squared(int id) {
        auto found=norm.try_emplace(id);
        Q &value=found.first->second;
        if(found.second) {
            for(int a:model.parts(id)) if(a && a!=id) {
                int b=id-a;
                Mask keep=model.nodes[a].use&model.nodes[b].use;
                if(keep) value+=model.inner(model.state(a,keep),model.state(b,keep));
            }
        }
        return value;
    }

    const Coeff &one(int id) {
        auto found=answer.try_emplace(id);
        Coeff &out=found.first->second;
        if(found.second) {
            for(int a:model.parts(id)) if(a && a!=id) {
                int b=id-a;
                Mask keep=model.nodes[a].use&model.nodes[b].use;
                const auto &lhs=push(a,keep,lhs_mark);
                if(!lhs.empty()) for(const auto &[v,f]:solve(b,keep)) {
                    Q match=0;
                    for(auto &[t,x]:lhs) match+=x*model.moment(t,v);
                    if(match) add_series(out,f,match);
                }
                if(!model.nodes[a].odd) {
                    Q z=squared(a);
                    if(z) add_series(out,one(b),-z);
                }
            }
            out.erase(out.upper_bound(end),out.end());
        }
        return out;
    }

public:
    OneSided(int c,int k,int count):center(c),end(k),n(count) {}

    // A second implementation of all positions. Reuse the right-hand
    // resolvent for all left probes; only the numerator is recomputed.
    void pairs(const std::map<Word,int> &raw,const std::vector<Word> &names,bool narrow) {
        model.calculate(0,raw);
        if(narrow) limits();
        int full=int(model.nodes.size())-1;
        std::vector<int> ids;
        for(const auto &w:names)
            ids.push_back(int(std::distance(raw.begin(),raw.find(w))));
        for(size_t i=0;i<ids.size();++i) {
            phi.clear();
            rhs_mark=ids[i];
            for(size_t j=i;j<ids.size();++j) {
                if(i==j && raw.at(names[i])==1) continue;
                answer.clear();
                lhs_mark=ids[j];
                Coeff L=one(full);
                std::cout<<" "<<i<<" "<<j;
                for(auto &[k,c]:L) check(k>=-n/2 || c==0,"pair pole order");
                for(int k=1;k<=n/2;++k) std::cout<<" "<<L[-k];
            }
        }
    }

    std::pair<Q,Coeff> calculate(const std::map<Word,int> &raw) {
        Q p=model.calculate(0,raw);
        int full=int(model.nodes.size())-1;
        return {p,one(full)};
    }
};
}

int main(int argc,char **argv) {
    int center=3,end=-1;
    bool narrow=(argc==2 && std::string(argv[1])=="--polar");
    bool paired=narrow || (argc==2 && std::string(argv[1])=="--pairs");
    if(argc==3 && std::string(argv[1])=="--origin") {
        center=0;
        end=std::stoi(argv[2]);
        check(0<=end && end<=32,"bad order");
    } else check(argc==1 || paired,"usage: oneside [--origin n | --pairs | --polar]");
    int id,length,n;
    while(std::cin>>id) {
        check(bool(std::cin>>length>>n) && id>=0 && !length && n>=2 && n<=14 && !(n%2),"header");
        std::map<Word,int> input;
        std::vector<Word> names;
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
            Word q=clean(w);
            if(!input[q]++) names.push_back(q);
        }
        OneSided solver(center,end,n);
        if(paired) {
            std::cout<<id;
            solver.pairs(input,names,narrow);
            std::cout<<std::endl;
            continue;
        }
        auto [p,L]=solver.calculate(input);
        std::cout<<id<<" "<<p;
        if(center) {
            for(auto &[k,c]:L) check(k>=-n/2 || c==0,"pole order");
            for(int k=1;k<=n/2;++k) std::cout<<" "<<L[-k];
        } else {
            for(auto &[k,c]:L) check(k>=-1 || c==0,"vacuum pole");
            check(2*L[0]==n*(n-1)*p,"static normalization");
            for(int k=0;k<=end;k+=2) std::cout<<" "<<2*L[k];
        }
        std::cout<<std::endl;
    }
    return std::cin.eof()?0:2;
}
