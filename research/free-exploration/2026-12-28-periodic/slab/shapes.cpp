// Connected even-incidence multisets on the 2 x 3 x 3 torus.
// Link (x,i) starts at x and goes FORWARD. Parallel edges on the
// two-step circle are separate variables, including in the boundary map.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Mask = std::uint64_t;
using Site = std::array<int,3>;
using Shape = std::vector<int>;
using Action = std::array<int,54>;
constexpr Site box{2,3,3};
constexpr Mask bit(int x) { return Mask{1}<<x; }
void check(bool b, const char* msg) { if(!b) throw std::runtime_error(msg); }
Site start(int f) { return {f/27,(f/9)%3,(f/3)%3}; }
int label(Site x, int normal) {
    int t=0;
    for (int i=0;i<3;++i) t=t*box[i]+(x[i]%box[i]+box[i])%box[i];
    return 3*t+normal;
}
Site step(Site x,int i) { ++x[i]; return x; }

struct Graph {
    std::array<Mask,54> boundary{}, touch{};
    std::array<std::vector<Action>,54> fix{};
    Graph() {
        for(int f=0; f<54; ++f) {
            auto x=start(f);
            int a=(f+1)%3,b=(f+2)%3;
            boundary[f]=bit(label(x,a)) | bit(label(step(x,a),b))
                      | bit(label(step(x,b),a)) | bit(label(x,b));
            check(__builtin_popcountll(boundary[f])==4,"face");
        }
        for(int i=0;i<54;++i)for(int j=0;j<54;++j)
            if(boundary[i]&boundary[j])touch[i]|=bit(j);

        for (auto pi:{Site{0,1,2},Site{0,2,1}})
        for(int signs=0; signs<8; ++signs)
        for(int v=0;v<18;++v) {
            auto shift=start(3*v);
            Action a{};
            for(int f=0;f<54;++f) {
                auto x=start(f);
                Site y{};
                for (int d=0;d<3;++d) {
                    // Reflect the anchored interval, then translate.
                    y[pi[d]]=shift[pi[d]]+((signs>>d)&1 ? -x[d]-(d!=f%3) : x[d]);
                }
                a[f]=label(y,pi[f%3]);
            }
            for(int f=0;f<54;++f)if(a[f]==(f%3!=0))fix[f].push_back(a);
        }
        for(int f=0;f<54;++f)check(fix[f].size()==(f%3==0?16:8),"anchor");
    }

    // A maximal-multiplicity face must land at the origin, with priority
    // to normal 0. If none has that normal, a maximal one lands at normal 1.
    std::pair<Shape,int> orbit(const Shape& s) const {
        std::array<int,54> count{};
        int top=0;
        for(int f:s) top=std::max(top,++count[f]);
        int target=1;
        for(int f:s)if(count[f]==top && f%3==0)target=0;
        Shape best,w(s.size());
        int stab=0;
        for(int f:s) {
            if(count[f]!=top || (f%3!=0)!=target)continue;
            count[f]=0;
            for(const auto& a:fix[f]) {
                for(size_t i=0;i<s.size();++i) w[i]=a[s[i]];
                std::sort(w.begin(),w.end());
                if(!stab || w<best) {best=w;stab=1;}
                else if(w==best)++stab;
            }
        }
        check(stab>0 && 288%stab==0,"stabilizer");
        return {best,stab};
    }

    std::vector<Mask> kernel() const {
        std::array<Mask,54> cols{}, change{};
        std::vector<Mask> odd;
        for(int i=0;i<54;++i) {
            Mask x=boundary[i],z=bit(i);
            while(x) {
                int j=__builtin_ctzll(x);
                if(!cols[j]) {cols[j]=x; change[j]=z; break;}
                x^=cols[j];z^=change[j];
            }
            if(!x) odd.push_back(z);
        }
        check(odd.size()==20,"nullity");
        return odd;
    }
    bool connected(const Shape& s) const {
        Mask set=0,reach=bit(s[0]);
        for(int f:s)set|=bit(f);
        for(;;) {
            Mask old=reach;
            for(int f:s)if(reach&bit(f))reach|=(set&touch[f]);
            if(old==reach) return reach==set;
        }
    }
    void run(int cutoff) const {
        auto base=kernel();
        std::vector<std::map<Shape,int>> rows(cutoff+1);
        for (int d:{0,1})rows[2].insert(orbit({d,d}));
        Mask v=0;
        for(int i=1;i<(1<<20);++i) {
            v^=base[__builtin_ctz(i)];
            int n=__builtin_popcountll(v);
            if(n>cutoff) continue;
            Shape s;
            for(Mask u=v;u;u&=u-1)s.push_back(__builtin_ctzll(u));
            rows[n].insert(orbit(s));
        }
        for(int n=2;n<=cutoff;++n) {
            long long connected_orbits=0, embeddings=0;
            for(const auto& [s,st]: rows[n]) {
                if(connected(s)) {
                    ++connected_orbits;
                    embeddings+=288/st;
                    std::cout<<n<<' '<<st;
                    for(int f:s)std::cout<<' '<<f;
                    std::cout<<'\n';
                }
                if(n+2>cutoff)continue;
                Mask neighborhood=0;
                for(int f:s)neighborhood|=touch[f];
                Shape t=s;
                for(;neighborhood;neighborhood&=neighborhood-1) {
                    int f=__builtin_ctzll(neighborhood);
                    t.resize(n); t.push_back(f);t.push_back(f);
                    rows[n+2].insert(orbit(t));
                }
            }
            if(!rows[n].empty())std::cerr<<"degree "<<n<<" total orbits "<<rows[n].size()
                 <<" connected "<<connected_orbits<<" embeddings "<<embeddings<<'\n';
            rows[n].clear();
            std::cout.flush();
        }
        check(bool(std::cout),"write");
    }
};
}
int main(int argc,char** argv) {
    int n=argc==2?std::stoi(argv[1]):14;
    check(n>=2 && n<=14,"order");
    Graph{}.run(n);
}
