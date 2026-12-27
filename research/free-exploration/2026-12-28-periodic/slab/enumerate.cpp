// Independent census. Visit all cube/seam subsets and all possible extra
// (distinct) paired faces, with no connectivity filter during generation.
// Audit the other program's orbit weights by all 288 maps on doubled centres.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
constexpr int M=54;
using Set=std::uint64_t;
using Totals=std::array<long long,15>;
using Shape=std::vector<int>;
using Perm=std::array<int,M>;
using V=std::array<int,3>;
constexpr V periods{2,3,3};
void need(bool ok,const char* name) { if(!ok) throw std::runtime_error(name); }
Set one(int i) {return Set(1)<<i;}
int card(Set s) {return __builtin_popcountll(s);}
V site(int t) {
    V x{};
    for(int i=2;i>=0;--i){x[i]=t%periods[i];t/=periods[i];}
    return x;
}
int number(V x,int axis) {
    int i=0;
    for(int d=0;d<3;++d)i=i*periods[d]+(x[d]+12)%periods[d];
    return 3*i+axis;
}
long long choose(int n,int r){
    long long c=1;
    for(int j=1;j<=r;++j)c=c*(n+1-j)/j;
    return c;
}

struct Census {
    std::array<Set,M> adjacency{},edges{};
    std::vector<Perm> group;
    Totals result{};
    std::array<Set,20> closed{};
    int limit;
    explicit Census(int n):limit(n) {
        for(int i=0;i<18;++i) {
            V x=site(i);
            for(int d=0;d<3;++d) {
                int f=number(x,d);
                for(int j=0;j<3;++j)if(j!=d){
                    V y=x;
                    y[3-d-j]++;
                    edges[f]^=one(number(x,j))^one(number(y,j));
                }
                if(i) {
                    V y=x;
                    y[d]++;
                    closed[i-1]^=one(f)^one(number(y,d));
                }
                if(x[d]==0) closed[17+d]^=one(f);
            }
        }
        for(int i=0;i<M;++i)for(int j=0;j<M;++j)
            if(edges[i]&edges[j])adjacency[i]|=one(j);
        for(Set s:closed)need(s && !boundary(s),"seed boundary");
        for(int sw=0;sw<=1;++sw)
        for(int mask=0;mask<8;++mask)
        for(int t=0;t<18;++t){
            Perm p{};
            V translation=site(t);
            for(int f=0;f<M;++f){
                V y=site(f/3);
                for(int d=0;d<3;++d) y[d]=2*y[d]+(d!=f%3);
                if(sw)std::swap(y[1],y[2]);
                int normal=-1;
                for(int d=0;d<3;++d){
                    int a=(mask>>d&1)?-y[d]:y[d];
                    a+=2*translation[d]+12;
                    if(a%2==0)normal=d;
                    y[d]=a/2;
                }
                need(normal>=0,"normal");
                p[f]=number(y,normal);
            }
            need(std::set<int>(p.begin(),p.end()).size()==M,"isometry");
            group.push_back(p);
        }
        need(group.size()==288,"group size");
    }
    Set boundary(Set s) const {
        Set e=0;
        for(;s;s&=s-1)e^=edges[__builtin_ctzll(s)];
        return e;
    }
    bool connected(Set m) const {
        Set todo=one(__builtin_ctzll(m));
        while(todo) {
            int i=__builtin_ctzll(todo);
            m&=~one(i);
            todo=(todo|adjacency[i])&m;
        }
        return m==0;
    }
    void add(Set s,int start,int odds,int extras) {
        // First distribute one pair to each extra face. Allocate every
        // further pair freely over all occupied faces by stars and bars.
        int m=odds+2*extras;
        if(s && connected(s)) {
            for(int k=0;m+2*k<=limit;++k)
                result[m+2*k]+=choose(odds+extras+k-1,k);
        }
        if(m+2>limit)return;
        for(int j=start;j<M;++j)
            if(!(s&one(j)))add(s|one(j),j+1,odds,extras+1);
    }
    void all() {
        for(unsigned i=0;i<(1u<<20);++i) {
            Set seed=0;
            for(unsigned j=i;j;j&=j-1) seed^=closed[__builtin_ctz(j)];
            need((seed==0)==(i==0),"seed dependence");
            if(card(seed)<=limit)add(seed,0,card(seed),0);
        }
    }
    void compare(std::istream& src) const {
        std::set<Shape> visited;
        Totals seen{},reps{};
        int n,st;
        while(src>>n>>st){
            need(n>=2 && n<=limit && st>0 && 288%st==0,"order");
            Shape w(n),z(n),best;
            Set odd=0,s=0;
            for(int& x:w) {
                need(bool(src>>x) && x>=0 && x<M,"index");
                odd^=one(x);s|=one(x);
            }
            need(std::is_sorted(w.begin(),w.end()) && !boundary(odd) && connected(s),"admissibility");
            int fixed=0;
            for(const auto& p:group){
                for(int j=0;j<n;++j)z[j]=p[w[j]];
                std::sort(z.begin(),z.end());
                if(z==w)++fixed;
                if(best.empty() || z<best)best=z;
            }
            need(visited.insert(best).second,"duplicate orbit");
            need(fixed==st,"wrong weight");
            seen[n]+=288/st;
            ++reps[n];
        }
        need(src.eof() && seen==result,"incomplete");
        for(int i=2;i<=limit;++i)if(result[i])
            std::cout<<i<<" orbits "<<reps[i]<<" direct count "<<result[i]<<'\n';
    }
};
}

int main(int argc,char**argv) {
    need(argc==3,"usage: enumerate reps order");
    std::ifstream src(argv[1]);
    int limit=std::stoi(argv[2]);
    need(bool(src) && limit>=2 && limit<=14,"input");
    Census c(limit);
    c.all();
    c.compare(src);
}
