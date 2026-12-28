// Scalar comparison graph for a 2 x 2 x 2 torus. This file adapts ../recouple/edges.cpp.
// Each row records a full Peter-Weyl label, including all vertex intertwiners.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using V=std::array<int,3>;
using Occupation=std::array<int,24>;
using Word=std::string; // sorted edge multiset. Labels 0,...,23
using i128=__int128_t;
using Int=std::int64_t;
constexpr Int scale=1000000000;

void require(bool ok,const char *what){if(!ok)throw std::runtime_error(what);}
int site(V x){return (x[0]&1)*4+2*(x[1]&1)+(x[2]&1);}
V xyz(int i){return {i/4,i/2%2,i%2};}
V step(V x,int d){++x[d];return xyz(site(x));}
int edge(V x,int d){return site(x)*3+d;}
int casimir(int a){return a*(a+2);}
int energy(const Word& x){
    int q=0,n=0,prev=-1;
    for(int i:x){
        if(i!=prev)n=0;
        q+=3+2*n++;
        prev=i;
    }
    return q;
}
struct Face {std::array<int,4> path,sites;};
struct Torus {
    std::array<std::vector<std::pair<int,int>>,8> incidence;
    std::vector<Face> squares;
    Occupation parity{};
    std::vector<Occupation> maps;
    // For each edge, keep just the symmetries mapping it to the least
    // possible label, using permutations of all three axes.
    std::array<std::vector<int>,24> origins;

    Torus(){
        for(int i=0;i<8;++i){
            V x=xyz(i);
            for(int a=0;a<3;++a){
                V y=step(x,a);
                int e=edge(x,a),j=site(y);
                incidence[i].push_back({e,j});
                incidence[j].push_back({e,i});
                if(!y[a])parity[e]=1<<a;
                for(int b=a+1;b<3;++b){
                    V z=step(x,b);
                    squares.push_back({{e,edge(y,b),edge(z,a),edge(x,b)},
                                       {i,j,site(step(y,b)),site(z)}});
                }
            }
        }
        V perm{0,1,2}; do{
        for(int mask=0;mask<8;++mask)
        for(int v=0;v<8;++v){
            Occupation p{};
            for(int e=0;e<24;++e){
                V x=xyz(e/3),y=xyz(v);
                int b=e%3;
                x={x[perm[0]],x[perm[1]],x[perm[2]]};b=int(std::find(perm.begin(),perm.end(),b)-perm.begin());
                for(int a=0;a<3;++a)
                    y[a]+=(mask>>a&1)?-x[a]-(a==b):x[a];
                p[e]=edge(y,b);
                if(!p[e])origins[e].push_back(int(maps.size()));
            }
            require(std::set<int>(p.begin(),p.end()).size()==24,"not a permutation");
            maps.push_back(p);
        }
        }while(std::next_permutation(perm.begin(),perm.end()));
        require(std::set<Occupation>(maps.begin(),maps.end()).size()==384,"group");
    }

    std::pair<Word,int> orbit(const Word& w)const{
        if(w.empty())return {"",1};
        Occupation n{};
        for(int q:w)++n[q];
        // Prefer edges of highest multiplicity. This restricts the choice of an
        // anchor, not the isometry group relating the inputs.
        int top=*std::max_element(n.begin(),n.end());
        Word best,tmp(w.size(),0);
        int fixed=0,prev=-1;
        for(int q:w){
            if(prev==q || n[q]!=top)continue;
            prev=q;
            for(int j:origins[q]){
                for(size_t k=0;k<w.size();++k)tmp[k]=char(maps[j][int(w[k])]);
                std::sort(tmp.begin(),tmp.end());
                if(best.empty() || tmp<best){best=tmp;fixed=1;}
                else if(tmp==best)++fixed;
            }
        }
        require(fixed>0 && 384%fixed==0,"stabilizer");
        return {best,384/fixed};
    }
    int charge(const Word& w)const{
        int b=0;
        for(int e:w)b^=parity[e];
        return b;
    }
};

struct Generate{
    const Torus& g;
    int limit;
    std::array<std::set<Word>,1> all;
    Occupation n{};
    Generate(const Torus& torus,int cut):g(torus),limit(cut){}
    bool valid(){
        for(auto& legs:g.incidence){
            int m=0,a=0;
            for(auto [e,v]:legs){a+=n[e];m=std::max(m,n[e]);}
            if(2*m>a)return false;
        }
        return true;
    }
    void grow(int start,int q){
        if(valid()){
            Word x;
            for(int i=0;i<24;i++)x.append(n[i],char(i));
            all[0].insert(g.orbit(x).first);
        }
        for(int i=start;i<24;i++){
            int r=q+4*n[i]+8;
            if(r<=limit){
                n[i]+=2;grow(i,r);n[i]-=2;
            }
        }
    }
    void build(){
        int masks[24]{};
        for(int i=0;i<8;i++)for(auto [e,y]:g.incidence[i])masks[e]|=1<<i;
        for(int i=0;i<24;i++)masks[i]|=g.parity[i]<<8;
        int parity=0,m=0;
        for(int t=0;t<1<<24;t++){
            if(t){int e=__builtin_ctz(t);parity^=masks[e];m^=1<<e;}
            // Test all parity assignments, including those later completed by pairs.
            if(!parity && 3*__builtin_popcount(m)<=limit){
                for(int i=0;i<24;i++)n[i]=m>>i&1;
                grow(0,3*__builtin_popcount(m));
            }
        }
        std::cerr<<"orbits "<<all[0].size()<<std::endl;
    }
};

// Return the largest numerator of the local recoupling norm squared.
// c is the total spin of the two plaquette legs, in doubled units.
int corner(const Torus& g,const Occupation& n,int site_id,int i,int j,int s,int t){
    int v=0,largest=0;
    for(auto [e,_]:g.incidence[site_id])if(e!=i && e!=j){
        v+=n[e];largest=std::max(largest,n[e]);
    }
    int a=n[i],b=n[j];
    require((a+b+v)%2==0,"odd vertex");
    int lo=std::max({std::abs(a-b),std::abs(a+s-b-t),2*largest-v});
    int hi=std::min({a+b,a+b+s+t,v});
    if(lo>hi)return 0;
    // Both endpoints have the required parity. The coefficient of c(c+2)
    // is -st, so only one of them can maximize the squared norm.
    int c=s*t>0?lo:hi;
    int z=2*(a+1+s)*(b+1+t)-s*t*(casimir(c)-casimir(a)-casimir(b));
    require(z>=0 && (c+v)%2==0,"invalid corner");
    return z;
}

Int ceil_root(Int numerator,Int den){
    require(numerator>0 && den>0 && 4*numerator<=den,"norm range");
    Int lo=0,hi=scale/2;
    i128 x=i128(numerator)*scale*scale;
    while(hi-lo>1){
        Int pivot=(hi+lo)/2;
        if(i128(pivot)*pivot*den>=x)hi=pivot;else lo=pivot;
    }
    return hi;
}

struct Graph {
    const Torus& g;
    std::vector<Word> states;
    std::vector<int> mult;
    std::unordered_map<Word,int> number;
    int low=0;
    std::map<std::pair<int,int>,Int> bonds;
    bool detail;
    Graph(const Torus& torus,bool record):g(torus),detail(record){}

    // Three pairings of four spin-1/2 legs, ordered by increasing edge label.
    // The sum of up/down signs identifies the local singular-value defect.
    void corners(int id,int j,Int t,const Occupation& n,const Face& f,const std::array<int,4>& s){
        std::vector<V> records;
        for(int a=0;a<4;++a){
            int b=(a+3)%4,x=f.sites[a],u=f.path[a],v=f.path[b];
            if(n[u]!=1 || n[v]!=1)continue;
            std::vector<int> legs;
            for(auto [e,_]:g.incidence[x])if(n[e])legs.push_back(e);
            if(legs.size()!=4 || std::any_of(legs.begin(),legs.end(),[&](int e){return n[e]!=1;}))
                continue;
            std::sort(legs.begin(),legs.end());
            int r=int(std::find(legs.begin(),legs.end(),u)-legs.begin());
            int h=int(std::find(legs.begin(),legs.end(),v)-legs.begin());
            int p=(r^h)-1;
            require(r<4 && h<4 && p>=0 && p<=2,"matching");
            records.push_back({x,p,s[a]+s[b]});
        }
        if(records.empty())return;
        std::cout<<id<<" "<<j<<" "<<t<<" "<<records.size();
        for(auto [x,p,c]:records)std::cout<<" "<<x<<" "<<p<<" "<<c;
        std::cout<<"\n";
    }

    int add(const Word& z,int size){
        auto [it,inserted]=number.try_emplace(z,int(states.size()));
        if(inserted){states.push_back(z);mult.push_back(size);}
        require(mult[it->second]==size,"orbit size");
        return it->second;
    }
    void row(int id){
        // The orbit list may grow, so preserve independent label storage.
        Word w=states[id];
        Occupation n{};
        for(int e:w)++n[e];
        for(auto& f:g.squares){
            int live=0;
            for(int i=0;i<4;++i)if(n[f.path[i]])live|=1<<i;
            for(int mask=live;mask>=0;mask=mask?((mask-1)&live):-1){
                std::array<int,4> s{};
                for(int i=0;i<4;++i)s[i]=(mask>>i&1)?-1:1;
                Int num=1,den=1024;
                for(int i=0;i<4 && num;++i){
                    int j=(i+3)%4,e=f.path[i];
                    num*=corner(g,n,f.sites[i],e,f.path[j],s[i],s[j]);
                    den*=(n[e]+1)*(n[e]+1+s[i]);
                }
                if(!num)continue;
                Occupation after=n;
                for(int i=0;i<4;++i)after[f.path[i]]+=s[i];
                Word x;
                for(int i=0;i<24;++i)x.append(after[i],char(i));

                auto [z,size]=g.orbit(x);
                int j=add(z,size);
                require(g.charge(w)==g.charge(z),"charge");
                Int t=ceil_root(num,den);
                bonds[{id,j}]+=t;
                if(detail)corners(id,j,t,n,f,s);
            }
        }
    }
    void build(const Generate& gen){
        for(auto& list:gen.all)for(auto& w:list){
            require(!g.charge(w),"nonneutral");
            auto [z,count]=g.orbit(w);
            require(z==w,"canonical");
            add(w,count);
        }
        low=int(states.size());
        for(int i=0;i<low;++i)row(i);
        for(int i=0;i<int(states.size());++i)require((i<low)==(energy(states[i])<=44),"coverage");
        for(const auto& [pair,v]:bonds){
            auto [i,j]=pair;
            if(j<low)require(v*mult[i]==bonds.at({j,i})*mult[j],"reverse");
            require(v*mult[i]%mult[j]==0,"reverse denominator");
        }
    }
    void write(std::ostream& out)const{
        out<<low<<" "<<states.size()<<" "<<bonds.size()<<" "<<scale<<"\n";
        for(int i=0;i<int(states.size());++i){
            const auto& w=states[i];
            out<<i<<" "<<mult[i]<<" "<<g.charge(w)<<" "<<energy(w)<<" "<<w.size();
            for(int c:w)out<<" "<<c;
            out<<"\n";
        }
        for(auto& [pair,z]:bonds)out<<pair.first<<" "<<pair.second<<" "<<z<<"\n";
        require(bool(out),"output");
    }
};
}
int main(int argc,char** argv)try{
    require(argc==2 || (argc==3 && std::string(argv[2])=="--corners"),"cut in quarter units");
    int cut=std::stoi(argv[1]);
    require(cut==44,"limit");
    Torus g;
    Generate rows(g,cut);
    rows.build();
    Graph bound(g,argc==3);
    bound.build(rows);
    if(argc==2)bound.write(std::cout);
    return 0;
}catch(const std::exception& e){
    std::cerr<<e.what()<<"\n";
    return 2;
}
