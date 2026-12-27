// Exact forward recursion with optional inhomogeneous columns for log overlaps.
#include "brackets.hpp"
#include <string>

namespace spin {
struct Row {
    std::vector<int> powers;
    int degree=0;
    Q p=0;
    std::vector<Poly> state;
    std::vector<Q> g,c;
    explicit Row(int columns):state(columns+1),g(columns+1),c(columns+1){}
    bool contains(const Row& t)const{
        for(size_t i=0;i<powers.size();++i)if(t.powers[i]>powers[i])return false;
        return true;
    }
};
Q inverse(Poly& v) {
    Q zero=0;
    auto pos=v.find(Term{});
    if(pos!=v.end()){
        zero=pos->second;
        v.erase(pos);
    }
    for(auto& [s,x]:v){
        int e=electric(s);
        insist(e>0,"zero mode");
        x*=4;
        x/=e;
    }
    return zero;
}

void evaluate(int id,int n,const std::map<Face,int>& input,int order,Cache& cache){
    std::vector<Face> f;
    std::vector<int> radix,offset;
    int count=1;
    for(auto [p,m]:input){
        f.push_back(p);
        radix.push_back(m+1);
        offset.push_back(count);
        count*=m+1;
    }
    std::vector<Row> rows(count,Row(order));
    std::vector<int> closed;
    rows[0].state[0][{}]=1;
    for(int i=1;i<count;++i){
        Row& r=rows[i];
        Profile left{};
        for(size_t j=0;j<f.size();++j){
            int t=i/offset[j]%radix[j];
            r.powers.push_back(t);
            r.degree+=t;
            for(int e:f[j])left[std::abs(e)]+=radix[j]-1-t;
        }
        std::vector<int> below;
        for(int t:closed)if(r.contains(rows[t]))below.push_back(t);
        for(int k=0;k<=std::min(r.degree,order);++k){
            auto& v=r.state[k];
            for(size_t j=0;j<f.size();++j)if(r.powers[j])
                for(auto& [s,x]:rows[i-offset[j]].state[k])cache.multiply(v,s,x,f[j],left);
            for(int t:below)if(rows[t].p!=0)
                for(auto& [s,x]:rows[i-t].state[k])if(viable(s,left))sum<Q>(v,s,-rows[t].p*x);
            if(k==r.degree)for(auto& [s,x]:r.state[0])sum(v,s,x);
            if(!k)r.p=inverse(v);
            else r.g[k]=inverse(v);
        }
        if(std::any_of(left.begin(),left.end(),[](auto t){return t%2!=0;})){
            insist(!r.p,"odd contribution");
            continue;
        }
        r.c=r.g;
        if(order)for(int t:below){
            auto& a=rows[t];auto& b=rows[i-t];
            Q ratio=Q(a.degree)/r.degree;
            for(int j=1;j<order;++j)if(a.c[j])
                for(int k=1;j+k<=order;++k)if(b.g[k])r.c[j+k]-=ratio*a.c[j]*b.g[k];
        }
        closed.push_back(i);
    }
    auto& end=rows.back();
    insist(end.degree==n && closed.back()==count-1,"terminal");
    std::cout<<id<<" "<<end.p;
    for(int j=1;j<=order;++j)std::cout<<" "<<end.c[j];
    std::cout<<std::endl;
}
}
int main(int argc,char**argv) try {
    using namespace spin;
    insist(argc==1 || (argc==2 && std::string(argv[1])=="--gram"),"mode");
    Cache cache;
    int id,size,n;
    while(std::cin>>id){
        insist(bool(std::cin>>size>>n) && id>=0 && !size && n>=2 && n<=16,"word");
        std::map<Face,int> input;
        Profile all{};
        for(int i=0;i<n;++i){
            Face f{};
            Profile seen{};
            for(int& x:f){
                insist(bool(std::cin>>x) && -Edges<=x && x<=Edges && x && !seen[std::abs(x)]++,"link");
                ++all[std::abs(x)];
            }
            ++input[f];
        }
        for(int x:all)insist(!(x%2),"input parity");
        evaluate(id,n,input,argc==2?n/2:0,cache);
    }
    return std::cin.eof()?0:2;
}
 catch(const std::exception& e){
    std::cerr<<e.what()<<'\n';
    return 2;
}
