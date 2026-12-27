// Meet two wave functions at a fixed electric label, retaining 4h as a formal power.
#ifndef MONOMIALS
#include "metric.hpp"
#else
#include "monomials.hpp"
#endif
#include <string>
namespace spin {
using Distribution=std::map<int,Q>;
using Columns=std::map<int,Distribution>;
struct Row {
    std::vector<int> powers;
    int degree=0;
    Q p=0;
    Poly wave;
    Columns g,c;
    bool contains(const Row& sub)const{
        for(size_t i=0;i<powers.size();++i)if(sub.powers[i]>powers[i])return false;
        return true;
    }
};
void add(Distribution& line,int key,const Q& value){
    if(value==0)return;
    auto it=line.try_emplace(key,0).first;
    it->second+=value;
    if(!it->second)line.erase(it);
}
void meet(const Poly& v,const Poly& w,Distribution& out,Metric& metric){
    if(v.empty()||w.empty())return;
    using Entry=Poly::value_type;
    std::map<Profile,std::vector<const Entry*>> by;
    for(auto& y:w)by[slots(y.first)].push_back(&y);
    for(auto& [s,x]:v){
        auto h=slots(s);
        auto p=by.find(h);
        if(p==by.end())continue;
        const int e=electric(s);
        insist(e>0,"vacuum in wave");
        for(auto y:p->second)add(out,e,x*y->second*metric.pair(s,y->first,h));
    }
}

void evaluate(int id,int n,const std::map<Face,int>& input,int order,Cache& cache,Metric& metric){
    std::vector<Face> faces;
    std::vector<int> radix,offset;
    int count=1;
    for(auto [p,m]:input){
        faces.push_back(p);
        radix.push_back(m+1);
        offset.push_back(count);
        count*=m+1;
    }
    std::vector<Row> rows(count);
    std::vector<int> closed;
    rows[0].wave[{}]=1;
    for(int i=1;i<count;++i){
        Row& r=rows[i];
        Profile left{};
        for(size_t j=0;j<faces.size();++j){
            int t=i/offset[j]%radix[j];
            r.powers.push_back(t);
            r.degree+=t;
            for(int e:faces[j])left[std::abs(e)]+=radix[j]-1-t;
        }
        bool even=std::none_of(left.begin(),left.end(),[](auto x){return x%2!=0;});
        if(r.degree>order&&!even)continue;
        std::vector<int> below;
        for(int t:closed)if(r.contains(rows[t]))below.push_back(t);
        if(r.degree<=order){
            auto& v=r.wave;
            for(size_t j=0;j<faces.size();++j)if(r.powers[j])
                for(auto& [s,x]:rows[i-offset[j]].wave)cache.multiply(v,s,x,faces[j],left);
            for(int t:below)if(rows[t].p!=0)
                for(auto& [s,x]:rows[i-t].wave)if(viable(s,left))sum<Q>(v,s,-rows[t].p*x);
            if(auto z=v.find(Term{}); z!=v.end()){
                insist(even,"odd pressure");
                r.p=z->second;
                v.erase(z);
            }
            for(auto& [s,x]:v){
                const int e=electric(s);
                insist(e>0,"electric");
                x*=4;
                x/=e;
            }
        }
        if(!even)continue;
        // Walk nonempty proper submultisets exactly once without binomial factors.
        int sub=0;
        while(true){
            size_t j=0;
            for(;j<faces.size();++j){
                if(sub/offset[j]%radix[j]<r.powers[j]){sub+=offset[j];break;}
                sub-=r.powers[j]*offset[j];
            }
            if(sub==i)break;
            insist(j<faces.size(),"submultiset");
            int d=rows[sub].degree;
            if(d>r.degree-d||r.degree-d>order)continue;
            meet(rows[sub].wave,rows[i-sub].wave,r.g[d],metric);
        }
        for(int k=1;2*k<r.degree && k<=order;++k)if(r.degree-k<=order)
            r.g[r.degree-k]=r.g[k];
        r.c=r.g;
        for(int t:below){
            const auto& u=rows[t];
            const auto& v=rows[i-t];
            Q ratio=Q(u.degree)/r.degree;
            for(auto& [j,lhs]:u.c)for(auto& [k,rhs]:v.g)
                if(j+k<=order && r.degree-j-k<=order)
                    for(auto& [x,l]:lhs)for(auto& [y,m]:rhs)
                        add(r.c[j+k],x+y,-ratio*l*m);
        }
        closed.push_back(i);
    }
    auto& end=rows.back();
    insist(end.degree==n && closed.back()==count-1,"terminal");
    std::cout<<id;
    for(auto& [k,row]:end.c)if(2*k<=n)
        for(auto& [e,v]:row)std::cout<<" "<<k<<":"<<e<<":"<<v;
    std::cout<<std::endl;
}
}

int main(int argc,char**argv) try {
    using namespace spin;
    insist(argc==2,"usage: meet maximum_wave_degree");
    const int order=std::stoi(argv[1]);
    insist(1<=order && order<=8,"degree");
    Cache cache;
    Metric metric;
    int id,size,n;
    while(std::cin>>id){
        insist(bool(std::cin>>size>>n) && id>=0 && !size && n>=2 && n<=2*order,"word");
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
        evaluate(id,n,input,order,cache,metric);
    }
    return std::cin.eof()?0:2;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
