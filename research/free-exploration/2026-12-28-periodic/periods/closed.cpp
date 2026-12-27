// Independent periodic-geometry audit. No bulk files, no rotational quotient.
// Coordinates label links by positive direction and squares by normal direction.
// For L=2 and 3 enumerate the closed binary chains by Gray code. Starting with
// each chain, adjoin repeated pairs, retaining all translation classes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace {
using Point = std::array<int,3>;
using Faces = std::vector<unsigned short>;
using Mask = unsigned __int128;

struct Hash {
    std::size_t operator()(const Faces& a) const {
        std::size_t r=0;
        for (int p:a) r=1027*r+p+1;
        return r;
    }
};
using Shapes=std::unordered_set<Faces, Hash>;

void require(bool ok, const char* detail) {
    if (!ok) throw std::runtime_error(detail);
}

Point add(Point x,Point y) {
    for(int d=0;d<3;++d) x[d]+=y[d];
    return x;
}
Point neg(Point x) {
    for(int& t:x)t=-t;
    return x;
}
Point step(Point x,int d) {
    x[d]++;
    return x;
}

struct Near {
    int id;
    Point displacement;
};

class Grid {
    int L,V,limit;
    std::vector<std::vector<Near>> adj;
    std::vector<Faces> translate;

    int mod(int a) const {return (a%L+L)%L;}

    int face(Point p,int d) const {
        return 3*((mod(p[0])*L+mod(p[1]))*L+mod(p[2]))+d;
    }

    Point position(int f) const {
        return {f/(3*L*L),(f/(3*L))%L,(f/3)%L};
    }

    Faces cube(int i) const {
        Faces s;
        auto x=position(3*i);
        for (int d=0; d<3; ++d) {
            s.push_back(face(x,d));
            s.push_back(face(step(x,d),d));
        }
        std::sort(s.begin(),s.end());
        return s;
    }

    Faces representative(const Faces& s) const {
        // Lowest lexicographic translated list has some face based at zero.
        Faces best,temp(s.size());
        for(int a:s) {
            const auto& shift=translate[a/3];
            for(size_t i=0;i<s.size();++i)temp[i]=shift[s[i]];
            std::sort(temp.begin(),temp.end());
            if(best.empty() || temp<best)best=temp;
        }
        return best;
    }

    void small(std::vector<Shapes>& byOrder) const {
        std::vector<Mask> gen;
        for (int i=1;i<V;++i) {
            Mask m=0;
            for (int f:cube(i))m^=Mask(1)<<f;
            gen.push_back(m);
        }
        for (int d=0;d<3;++d) {
            Mask m=0;
            for (int i=0;i<V;++i) if (!position(3*i)[d])m|=Mask(1)<<(3*i+d);
            gen.push_back(m);
        }
        require(gen.size()<=29,"short tori only");
        Mask m=0;
        std::array<int,15> counts{};
        for(unsigned index=1;index<(1u<<gen.size());++index) {
            m^=gen[__builtin_ctz(index)];
            int size=__builtin_popcountll((std::uint64_t)m)+__builtin_popcountll((std::uint64_t)(m>>64));
            require(size>0,"dependent generators");
            if(size>limit) continue;
            ++counts[size];
            Faces s;
            for(int p=0;p<3*V;++p) if((m>>p)&1)s.push_back(p);
            byOrder[size].insert(representative(s));
        }
        std::cerr<<"binary supports "<<L;
        for(int n=1;n<=limit;++n)if(counts[n])std::cerr<<" "<<n<<"="<<counts[n];
        std::cerr<<"\n";
    }

    // A necessary condition: every slab in at least one direction has a face.
    bool feasible(const Faces& s) const {
        std::array<unsigned,3> occupied{};
        for(int f:s) {
            Point x=position(f);
            for(int d=0;d<3;++d)if(d!=f%3)occupied[d]|=1u<<x[d];
        }
        int left=(limit-int(s.size()))/2;
        for(auto w:occupied) if(__builtin_popcount(w)+left>=L)return true;
        return false;
    }

    bool wraps(const Faces& s) const {
        std::array<int,14> queue{};
        std::array<Point,14> offsets{};
        std::array<bool,14> seen{};
        seen[0]=true;
        int used=1;
        bool wraps=false;
        for(int i=0;i<used;++i) {
            int f=s[queue[i]];
            for(auto [p,delta]:adj[f]) {
                auto it=std::lower_bound(s.begin(),s.end(),p);
                if(it==s.end() || *it!=p)continue;
                int j=int(it-s.begin());
                Point coord=add(offsets[queue[i]],delta);
                if(seen[j]) {
                    if(offsets[j]!=coord)wraps=true;
                } else {
                    seen[j]=true;
                    offsets[j]=coord;
                    queue[used++]=j;
                }
            }
        }
        return wraps && used==int(std::unique_copy(s.begin(),s.end(),queue.begin())-queue.begin());
    }

public:
    Grid(int size,int n) : L(size), V(L*L*L), limit(n), adj(3*V), translate(V,Faces(3*V)) {
        require(L>=2 && L<=7 && limit<=14,"input");
        for(int i=0;i<V;++i)for(int f=0;f<3*V;++f)
            translate[i][f]=face(add(position(f),neg(position(3*i))),f%3);

        // List the 12 possible edge neighbors before reducing coordinates.
        // This preserves the two different displacements on circumference 2.
        for(int f=0;f<3*V;++f) {
            int normal=f%3;
            for(int d=0;d<3;++d)if(d!=normal)for(int e:{-1,1}) {
                Point u{};
                u[d]=e;
                adj[f].push_back({face(add(position(f),u),normal),u});
                for(int t:{-1,0}) {
                    Point v{};
                    v[d]=(e==1);
                    v[normal]=t;
                    adj[f].push_back({face(add(position(f),v),d),v});
                }
            }
            require(adj[f].size()==12,"neighbors");
        }
    }

    void run(std::ostream& out) const {
        std::vector<Shapes> byOrder(limit+1);
        for(unsigned short d=0;d<3;++d)byOrder[2].insert(Faces{d,d});
        if(L<=3)small(byOrder);
        else {
            // At order <=14 and L>=4 only a cube or an adjacent pair of
            // cubes can be a nonempty odd seed for a wrapping support.
            auto one=cube(0);
            byOrder[6].insert(one);
            for(int d=0;d<3;++d) {
                auto other=cube(face(step(Point{},d),0)/3);
                Faces sum;
                std::set_symmetric_difference(one.begin(),one.end(),other.begin(),other.end(),
                                              std::back_inserter(sum));
                byOrder[10].insert(representative(sum));
            }
        }
        for(int n=2;n<=limit;++n) {
            std::set<Faces> found;
            for(const auto& s:byOrder[n]) {
                if(!feasible(s))continue;
                if(n>=2*L && wraps(s))found.insert(s);
                if(n+2>limit)continue;
                Faces choices;
                for(int f:s) {
                    choices.push_back(f);
                    for(auto [j,delta]:adj[f]) choices.push_back(j);
                }
                std::sort(choices.begin(),choices.end());
                choices.erase(std::unique(choices.begin(),choices.end()),choices.end());
                for(int f:choices) {
                    Faces t=s;
                    t.push_back(f);
                    t.push_back(f);
                    if(feasible(t))byOrder[n+2].insert(representative(t));
                }
            }
            for(const auto& s:found) {
                out<<L<<" "<<n;
                for(int f:s)out<<" "<<f;
                out<<"\n";
            }
            if(!found.empty())std::cerr<<"translation classes "<<L<<" "<<n<<" "<<found.size()<<"\n";
            Shapes().swap(byOrder[n]);
        }
    }
};
} // namespace

int main(int argc,char** argv) {
    require(argc==2,"output path needed");
    std::ofstream file(argv[1]);
    require(bool(file),"cannot open");
    for(int l=2;l<=7;++l)Grid(l,l==2?10:14).run(file);
    require(bool(file),"cannot write");
}
