// All ordered pairs at once. The mixed (zero frequency) propagation
// is transposed; the one-mark propagations are still forward solves.
#define SU2_HARMONIC_KERNEL_ONLY
#include "../bulk/route.cpp"
#include <deque>

namespace {
struct Band {
    int first=0,last=-1,d=0;
    std::vector<Q> data;
    void reset(int a,int b,int m) {
        first=a; last=b; d=m;
        require(first<=last,"empty Laurent range");
        data.resize((b-a+1)*d);
    }
    Q *row(int k) { return data.data()+d*(k-first); }
    const Q *row(int k) const { return data.data()+d*(k-first); }

    void add(const Band &other,const Q &scale,int shift) {
        if(!scale || other.data.empty()) return;
        int lo=std::max(first,other.first-shift);
        int hi=std::min(last,other.last-shift);
        if(hi<lo) return;
        Q *to=row(lo);
        const Q *from=other.row(lo+shift);
        for(int i=0;i<(hi-lo+1)*d;++i) if(from[i]) to[i]+=scale*from[i];
    }

    void divide(int den,int sign) {
        // Divide by den/4 - sign*x, low powers first.
        require(den>0,"denominator");
        for(int k=first;k<=last;++k) {
            Q *r=row(k);
            for(int a=0;a<d;++a) {
                if(k>first) {
                    if(sign>0) r[a]+=r[a-d];
                    else r[a]-=r[a-d];
                }
                if(r[a]) {
                    r[a]*=4;
                    r[a]/=den;
                }
            }
        }
    }
};

struct Node;
struct Step { Node *source; int mark; Q factor; };
struct Product { Node *pressure,*column; };
struct Node {
    int degree4=0,order=0;
    Q value=0,adjoint=0;
    std::vector<Step> steps;
    std::vector<Product> terms;
    Band plus,minus;
};
using Layer=std::unordered_map<State,Node*,StateHash>;
using Grid=std::vector<std::vector<std::vector<Q>>>;

void forward(Node &u,int n,int d) {
    int e=u.degree4, j=u.order;
    require(e!=12 || (j%2)==1,"resonant parity");
    int shift=int(e==12);
    u.plus.reset(0,(n-j+1)/2-1,d);
    u.minus.reset(-((j+1)/2),(n-j)/2-1,d);
    for(const auto &a:u.steps) {
        const Node &v=*a.source;
        const auto &c=a.factor;
        u.plus.add(v.plus,c,0);
        u.minus.add(v.minus,c,shift);
        u.value+=v.value*c;
        u.plus.row(0)[a.mark]+=c*v.value;
        if(-shift<=u.minus.last) u.minus.row(-shift)[a.mark]+=c*v.value;
    }
    for(const auto &a:u.terms) {
        const Node &p=*a.pressure,&v=*a.column;
        u.value-=p.value*v.value;
        u.plus.add(p.plus,-v.value,0);
        u.plus.add(v.plus,-p.value,0);
        u.minus.add(p.minus,-v.value,shift);
        u.minus.add(v.minus,-p.value,shift);
    }
    if(e) {
        u.value*=4;
        u.value/=e;
        u.plus.divide(e+12,1);
        if(!shift) u.minus.divide(e-12,-1);
    }
}

void mixed(Grid &out,const Band &a,const Band &b,const Q &factor,int d) {
    for(int i=a.first;i<=a.last;++i) for(int j=b.first;j<=b.last && i+j<0;++j) {
        auto &block=out.at(-1-i-j);
        const Q *x=a.row(i),*y=b.row(j);
        for(int p=0;p<d;++p) if(x[p]) {
            Q f=factor*x[p];
            for(int q=0;q<d;++q) if(y[q]) block[p][q]+=f*y[q];
        }
    }
}

void reverse_mixed(Node &u,Grid &out,int d) {
    if(!u.adjoint) return;
    Q weight=u.adjoint;
    if(u.degree4) {
        weight*=4;
        weight/=u.degree4;
    }
    for(auto &a:u.steps) {
        Node &v=*a.source;
        Q c=weight*a.factor;
        v.adjoint+=c;
        // Only the incoming negative-frequency column can contain poles.
        for(int k=v.minus.first;k<=v.minus.last && k<0;++k) {
            auto &r=out.at(-k-1)[a.mark];
            const Q *y=v.minus.row(k);
            for(int j=0;j<d;++j) if(y[j]) r[j]+=c*y[j];
        }
    }
    for(auto &a:u.terms) {
        Node &p=*a.pressure,&v=*a.column;
        p.adjoint-=weight*v.value;
        v.adjoint-=weight*p.value;
        mixed(out,p.plus,v.minus,-weight,d);
        mixed(out,v.plus,p.minus,-weight,d);
    }
}

Grid all_pairs(const std::vector<Word> &names,const std::vector<int> &counts,int n,bool report) {
    std::vector<int> strides;
    const int d=static_cast<int>(names.size());
    int length=1;
    for(int c:counts) {
        strides.push_back(length);
        length*=c+1;
    }
    std::vector<std::vector<int>> powers(length,std::vector<int>(d));
    std::vector<Layer> layers(length);
    std::deque<Node> dag(1);
    dag.front().value=1;
    layers[0][State{}]=&dag.front();
    std::vector<std::pair<int,Node*>> ps;
    static Cache cache;
    for(int a=1;a<length;++a) {
        Counts left{};
        int order=0;
        for(int i=0;i<d;++i) {
            int k=powers[a][i]=a/strides[i]%(counts[i]+1);
            order+=k;
            for(char x:names[i]) left[edge(x)]+=counts[i]-k;
        }
        auto &layer=layers[a];
        auto slot=[&](const State &m) {
            auto [it,inserted]=layer.try_emplace(m,nullptr);
            if(inserted) {
                dag.emplace_back();
                it->second=&dag.back();
                it->second->degree4=degree(m);
                it->second->order=order;
            }
            return it->second;
        };
        for(int i=0;i<d;++i) if(powers[a][i]) {
            for(const auto &[m,source]:layers[a-strides[i]]) {
                Poly image;
                multiply(image,m,1,names[i],left,cache);
                for(const auto &[v,c]:image) slot(v)->steps.push_back({source,i,c});
            }
        }
        for(const auto &[b,p]:ps) {
            bool subset=true;
            for(int i=0;i<d;++i) if(powers[b][i]>powers[a][i]) {subset=false;break;}
            if(!subset) continue;
            for(const auto &[v,source]:layers[a-b]) if(allowed(v,left))
                slot(v)->terms.push_back({p,source});
        }
        auto k=layer.find(State{});
        if(a+1==length) {
            require(layer.empty() || (layer.size()==1 && k!=layer.end()),"target support");
            if(k!=layer.end()) k->second->adjoint=1;
            break;
        }
        for(auto &[v,p]:layer) forward(*p,n,d);
        if(k!=layer.end()) {
            ps.emplace_back(a,k->second);
            layer.erase(k);
        }
    }
    Grid out(n/2,std::vector<std::vector<Q>>(d,std::vector<Q>(d)));
    size_t active=0,steps=0,products=0;
    for(auto i=dag.rbegin();i!=dag.rend();++i) {
        active+=i->adjoint!=0;
        steps+=i->steps.size();
        products+=i->terms.size();
        reverse_mixed(*i,out,d);
    }
    if(report) std::cerr<<" vertices "<<dag.size()<<" active "<<active
                        <<" steps "<<steps<<" products "<<products<<std::endl;
    return out;
}
}

int main(int argc,char **argv) {
    bool report=false;
    for(int i=1;i<argc;++i) {
        std::string s=argv[i];
        if(s=="--profile") report=true;
        else require(s=="--pairs","usage: paired [--pairs] [--profile]");
    }
    int id,n,length;
    while(std::cin>>id) {
        require(bool(std::cin>>length>>n) && id>=0 && !length && n>0 && n<=14 && !(n%2),"bad header");
        std::vector<Word> names;
        std::vector<int> counts;
        Counts total{};
        for(int j=0;j<n;++j) {
            Word w;
            Counts seen{};
            for(int k=0;k<4;++k) {
                int e;
                require(bool(std::cin>>e) && e!=0 && e>=-MaxLabel && e<=MaxLabel
                        && !seen[std::abs(e)]++,"bad edge");
                w.push_back(letter(e));
                ++total[std::abs(e)];
            }
            require(canonical(w),"square");
            auto it=std::find(names.begin(),names.end(),w);
            if(it==names.end()) { names.push_back(w); counts.push_back(1); }
            else ++counts.at(it-names.begin());
        }
        for(int c:total) require(c%2==0,"odd edge");
        if(report) std::cerr<<id;
        auto out=all_pairs(names,counts,n,report);
        std::cout<<id;
        for(size_t i=0;i<names.size();++i) for(size_t j=i;j<names.size();++j) {
            if(i==j && counts[i]<2) {
                for(auto &q:out) require(q[i][j]==0,"forbidden repeat");
                continue;
            }
            std::cout<<" "<<i<<" "<<j;
            for(auto &q:out) {
                require(q[i][j]==q[j][i],"time reversal");
                std::cout<<" "<<q[i][j];
            }
        }
        std::cout<<std::endl;
    }
    return std::cin.eof()?0:2;
}
