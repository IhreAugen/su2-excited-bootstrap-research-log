// Independent evaluation of the heat insertion through a forced wave equation.
// The projector and its normalization here use actual trace words.
#define SU2_HARMONIC_KERNEL_ONLY
#include "../../2026-12-26-boundary/bulk/route.cpp"

namespace {
using Key=std::pair<int,int>; // (degree of the source, inserted 4h)
using Series=std::map<Key,Q>;

struct Solution{
    int total=0;
    std::vector<int> digits;
    Q p=0;
    Poly psi;
    std::map<Key,Poly> rhs;
    Series N,logN;
    bool includes(const Solution& sub) const {
        for(size_t j=0;j<digits.size();++j)if(digits[j]<sub.digits[j])return false;
        return true;
    }
};

Q solve(Poly& v){
    Q q=0;
    if(auto p=v.find(State{});p!=v.end()){
        q=p->second;
        v.erase(p);
    }
    for(auto& [m,x]:v){
        const int e=degree(m);
        require(e>0,"resolvent");
        x*=4;
        x/=e;
    }
    return q;
}

void compute(int id,int n,const std::map<Word,int>& input,int cut){
    static Cache cache;
    std::vector<Word> faces;
    std::vector<int> powers,step;
    int count=1;
    for(const auto& [w,k]:input){
        step.push_back(count);
        faces.push_back(w);
        powers.push_back(k);
        count*=k+1;
    }
    std::vector<Solution> v(count);
    v[0].psi[State{}]=1;
    std::vector<int> neutral;
    const int half=n/2;
    for(int a=1;a<count;++a){
        auto& s=v[a];
        Counts rem{};
        for(size_t j=0;j<faces.size();++j){
            int r=a/step[j]%(powers[j]+1);
            s.total+=r;
            s.digits.push_back(r);
            for(char z:faces[j]) rem[edge(z)]+=powers[j]-r;
        }
        auto needed=[&](Key e){return s.total-e.first<=cut;};
        for(size_t j=0;j<faces.size();++j)if(s.digits[j]){
            const Solution& t=v[a-step[j]];
            auto action=[&](Poly& dest,const Poly& y){
                for(const auto& [m,x]:y)multiply(dest,m,x,faces[j],rem,cache);
            };
            if(s.total<=cut)action(s.psi,t.psi);
            for(const auto& [key,f]:t.rhs)if(needed(key))action(s.rhs[key],f);
        }
        std::vector<int> proper;
        for(int b:neutral)if(s.includes(v[b])){
            proper.push_back(b);
            if(!v[b].p)continue;
            const auto& t=v[a-b];
            auto subtract=[&](Poly& out,const Poly& y){
                for(const auto& [m,x]:y)if(allowed(m,rem))add(out,m,-v[b].p*x);
            };
            if(s.total<=cut)subtract(s.psi,t.psi);
            for(const auto& [key,f]:t.rhs)if(needed(key))subtract(s.rhs[key],f);
        }
        if(s.total<=cut)s.p=solve(s.psi);
        // In the source insert the monomial z^(4h); propagation preserves the key.
        if(s.total<=half)
            for(const auto& [m,x]:s.psi)add(s.rhs[{s.total,degree(m)}],m,x);
        for(auto& [key,f]:s.rhs){
            Q scalar=solve(f);
            if(scalar!=0)s.N[key]=scalar;
        }
        if(std::any_of(rem.begin(),rem.end(),[](int x){return x%2;})){
            require(!s.p&&s.N.empty(),"unpaired edges");continue;
        }
        // Euler derivative in the left variable, degree >= 1 for every entry.
        s.logN=s.N;
        for(int b:proper)for(const auto& [i,x]:v[b].logN)if(x!=0)
            for(const auto& [j,y]:v[a-b].N){
                int k=i.first+j.first;
                if(k<=half && s.total-k<=cut)
                    s.logN[{k,i.second+j.second}]-=x*y*i.first/k;
            }
        neutral.push_back(a);
    }
    const auto& last=v.back();
    require(last.total==n && neutral.back()==count-1,"terminal word");
    std::cout<<id;
    for(const auto& [key,x]:last.logN)if(x!=0)std::cout<<" "<<key.first<<":"<<key.second<<":"<<x;
    std::cout<<std::endl;
}
}
int main(int argc,char**argv)try{
    require(argc==2,"usage: response maximum_wave_degree");
    int cut=std::stoi(argv[1]);
    require(cut>=1 && cut<=7,"degree");
    int id,size,n;
    while(std::cin>>id){
        require(bool(std::cin>>size>>n) && id>=0 && size==0 && n>=2 && n<=2*cut,"word");
        std::map<Word,int> input;
        Counts all{};
        for(int j=0;j<n;++j){
            Counts seen{};
            Word w;
            for(int i=0;i<4;++i){
                int e;
                require(bool(std::cin>>e)&&e>=-MaxLabel&&e<=MaxLabel&&e&&!seen[std::abs(e)]++,"edge");
                w.push_back(letter(e)); ++all[std::abs(e)];
            }
            require(canonical(w),"word orientation");
            ++input[w];
        }
        for(int x:all)require(x%2==0,"parity");
        compute(id,n,input,cut);
    }
    return std::cin.eof()?0:2;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
