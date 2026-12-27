// Connected overlap by an inhomogeneous ground-state equation.
// The imported angular-momentum kernel is the original one, unchanged.
#define SU2_HARMONIC_KERNEL_ONLY
#include "../../2026-12-26-boundary/bulk/route.cpp"

namespace {
struct Index {
    int total=0;
    std::vector<int> digits;
    std::vector<Poly> state; // slot 0: wave, k>0: [z^k] of the forced solution
    Q pressure;
    std::vector<Q> gram,loggram;
    explicit Index(int d,int h):digits(d),state(h+1),gram(h+1),loggram(h+1) {}
};

bool subset(const Index &a,const Index &b) {
    for(size_t i=0;i<a.digits.size();++i) if(a.digits[i]>b.digits[i]) return false;
    return true;
}

// h^{-1} Q on all retained harmonics. The vacuum entry is returned separately.
Q invert(Poly &p) {
    Q val=0;
    auto hit=p.find(State{});
    if(hit!=p.end()) { val=hit->second; p.erase(hit); }
    for(auto &[m,x]:p) {
        int d=degree(m);
        require(d>0,"nonpositive harmonic");
        x*=4; x/=d;
    }
    return val;
}

void calculate(int id,int n,const std::map<Word,int> &input) {
    std::vector<Word> face;
    std::vector<int> stride,repeats;
    int count=1;
    for(const auto &[w,m]:input) {
        face.push_back(w);
        stride.push_back(count);
        repeats.push_back(m);
        count*=m+1;
    }
    const int d=int(face.size()),half=n/2;
    std::vector<Index> v(count,Index(d,half));
    v[0].state[0][State{}]=1;
    std::vector<int> energy_terms,even;
    static Cache cache;

    for(int i=1;i<count;++i) {
        auto &a=v[i];
        Counts rem{};
        for(int j=0;j<d;++j) {
            a.digits[j]=i/stride[j]%(repeats[j]+1);
            a.total+=a.digits[j];
            for(char x:face[j]) rem[edge(x)]+=repeats[j]-a.digits[j];
        }
        std::vector<int> previous;
        for(int b:energy_terms) if(subset(v[b],a)) previous.push_back(b);
        for(int k=0;k<=std::min(half,a.total);++k) {
            Poly &rhs=a.state[k];
            for(int j=0;j<d;++j) if(a.digits[j])
                for(const auto &[m,x]:v[i-stride[j]].state[k])
                    multiply(rhs,m,x,face[j],rem,cache);
            for(int b:previous)
                for(const auto &[m,x]:v[i-b].state[k])
                    if(allowed(m,rem)) add(rhs,m,-v[b].pressure*x);
            // The forcing is [t^a] psi(zt). The unknown constant drops on projection.
            if(k==a.total)
                for(const auto &[m,x]:a.state[0]) add(rhs,m,x);
            Q val=invert(rhs);
            if(k==0) {
                a.pressure=val;
                if(val!=0) energy_terms.push_back(i);
            } else {
                a.gram[k]=val;
            }
        }
        if(std::any_of(rem.begin(),rem.end(),[](int v){return v%2!=0;})) continue;
        a.loggram=a.gram;
        for(int b:even) if(subset(v[b],a)) {
            const auto &u=v[b],&w=v[i-b];
            Q factor=Q(u.total)/a.total;
            for(int j=1;j<=half;++j) if(u.loggram[j]!=0)
                for(int k=1;k+j<=half;++k) if(w.gram[k]!=0)
                    a.loggram[j+k]-=factor*u.loggram[j]*w.gram[k];
        }
        even.push_back(i);
    }
    auto &result=v.back();
    require(result.total==n && even.back()==count-1,"bad multiset");
    std::cout<<id<<" "<<result.pressure;
    for(int i=1;i<=half;++i) std::cout<<" "<<result.loggram[i];
    std::cout<<std::endl;
}
} // namespace

int main() {
    int id,length,n;
    while(std::cin>>id) {
        require(bool(std::cin>>length>>n) && length==0 && id>=0 && n>=2 && n<=14,"header");
        std::map<Word,int> input;
        Counts all{};
        for(int j=0;j<n;++j) {
            Counts distinct{};
            Word w;
            for(int k=0;k<4;++k) {
                int e;
                require(bool(std::cin>>e) && e>=-MaxLabel && e<=MaxLabel &&
                        e!=0 && !distinct[std::abs(e)]++,"label");
                w.push_back(letter(e));
                ++all[std::abs(e)];
            }
            require(canonical(w),"face");
            ++input[w];
        }
        for(int x:all) require(x%2==0,"parity");
        calculate(id,n,input);
    }
    return std::cin.eof()?0:2;
}
