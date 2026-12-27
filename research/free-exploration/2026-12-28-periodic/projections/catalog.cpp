// Matrix elements <W^a i, 1_{4h=e} W^b j>.  The two calculation modes
// differ in both ordering by parity masks and the final spin contraction.
#include "traces.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <tuple>
#include <unordered_map>
#include <string>

namespace su2 {
struct Term { int weight=0; Loops loops; };
struct State {int sector,h,norm; Mask parity; std::vector<Term> expansion;};
struct Extra {Mask parity; int a,p,q,factor;};
using Item=std::array<int,4>;
using Entry=std::map<int,Q>;
using Matrices=std::map<Item,Entry>;
using Group=std::unordered_map<Mask,std::vector<Extra>>;

Mask parity(const Word& w) {
    Mask bits=0;
    for(int e:w){
        guard(e && std::abs(e)<=54,"edge ID");
        bits^=Mask(1)<<(std::abs(e)-1);
    }
    return bits;
}
struct Catalog {
    std::vector<Word> faces;
    std::vector<State> states;
    std::vector<Extra> items;
    Matrices data;
    long calls=0;

    Word read(std::istream& input,int n){
        guard(n>=2 && n<=6,"loop");
        Word z(n);
        for(int& x:z)guard(bool(input>>x),"label");
        return z;
    }

    Catalog(std::istream& input,int maximum) {
        int size,count;
        guard(bool(input>>size>>count) && size==54 && count>0,"box");
        for(int j=0;j<size;++j)faces.push_back(read(input,4));
        for(int i=0;i<count;++i) {
            State s{};
            int m;
            guard(bool(input>>s.sector>>s.h>>s.parity>>s.norm>>m) && m>0,"state");
            for(int l=0;l<m;++l){
                int t;
                Term v;
                guard(bool(input>>v.weight>>t) && t>=0,"trace product");
                Mask y=0;
                for(int j=0;j<t;++j) {
                    int n;
                    guard(bool(input>>n),"length");
                    v.loops.push_back(read(input,n));
                    y^=parity(v.loops.back());
                }
                guard(y==s.parity,"mask");
                s.expansion.push_back(v);
            }
            states.push_back(s);
        }
        // Keep the same indices in partial runs.
        if(maximum<count)states.resize(maximum);
        items.push_back({0,0,-1,-1,1});
        for(int p=0;p<size;++p){
            items.push_back({parity(faces[p]),1,p,-1,1});
            for(int q=0;q<=p;++q)
                items.push_back({parity(faces[p])^parity(faces[q]),2,p,q,p==q?1:2});
        }
    }

    template<bool other>
    void add(int i,int j,const Extra& f,const Extra& g,Exact& out) {
        guard((states[i].parity^f.parity)==(states[j].parity^g.parity),"mismatch");
        for(const auto& a:states[i].expansion)for(const auto& b:states[j].expansion){
            Contract c;
            for(const auto& w:a.loops)c.put(w,true);
            if(f.a)c.put(faces[f.p],true);
            if(f.a==2)c.put(faces[f.q],true);
            for(const auto& w:b.loops)c.put(w,false);
            if(g.a)c.put(faces[g.p],false);
            if(g.a==2)c.put(faces[g.q],false);
            ++calls;
            c.collect<other>(out,a.weight*b.weight*f.factor*g.factor);
        }
    }
    void save(int i,int j,int a,int b,Exact& out){
        Item key{i,j,a,b};
        for(int k=0;k<=DEG;++k)if(out[k]!=0){
            if(a==0)guard(k==states[i].h,"row eigenvalue");
            if(b==0)guard(k==states[j].h,"column eigenvalue");
            Q z=out[k]/(1<<(a+b));
            if(i==j && a==b)guard(z>0,"negative norm");
            if(a==0 && b==0)guard(i==j && z==states[i].norm,"orthogonal basis");
            data[key][k]=z;
        }
    }
    void direct(){
        Group collection;
        for(auto t:items)collection[t.parity].push_back(t);
        for(int i=0;i<int(states.size());++i){
            for(int j=0;j<int(states.size());++j)if(states[i].sector==states[j].sector) {
                Exact m[3][3]{};
                Mask y=states[i].parity^states[j].parity;
                for(const auto& l:items){
                    auto pos=collection.find(y^l.parity);
                    if(pos==collection.end())continue;
                    for(const auto& r:pos->second)if(l.a<r.a || (l.a==r.a && i<=j))
                        add<false>(i,j,l,r,m[l.a][r.a]);
                }
                for(int a=0;a<=2;++a)for(int b=a;b<=2;++b)save(i,j,a,b,m[a][b]);
            }
            if((i+1)%32==0)std::cerr<<"rows "<<i+1<<" calls "<<calls<<" diagrams "<<Contract::diagrams<<'\n';
        }
    }
    void alternate(){
        // Index the states and their images by the odd links of the product.
        struct Index{int i,t;};
        std::unordered_map<Mask,std::vector<Index>> linked;
        for(int i=0;i<int(states.size());++i)for(int t=0;t<int(items.size());++t)
            linked[states[i].parity^items[t].parity].push_back({i,t});
        for(int i=0;i<int(states.size());++i){
            std::map<Item,Exact> group;
            for(const auto& left:items){
                for(auto [j,id]:linked.at(left.parity^states[i].parity)) {
                    const auto& right=items[id];
                    if(left.a>right.a || (left.a==right.a && i>j))continue;
                    auto& block=group[{i,j,left.a,right.a}];
                    // Reverse the arguments in the trace surgery calculation.
                    add<true>(j,i,right,left,block);
                }
            }
            for(auto& [keys,v]:group)save(i,keys[1],keys[2],keys[3],v);
            if((i+1)%32==0)std::cerr<<"rows "<<i+1<<" calls "<<calls<<" diagrams "<<Contract::diagrams<<'\n';
        }
    }
    void write(std::ostream& f) const {
        long entries=0;
        for(int i=0;i<int(states.size());++i)guard(data.count({i,i,0,0})==1,"missing basis");
        for(const auto& [k,row]:data)for(const auto& [e,z]:row){
            for(int t:k)f<<t<<' ';
            f<<e<<' '<<z<<'\n';++entries;
        }
        guard(bool(f),"file");
        std::cerr<<"states "<<states.size()<<" calls "<<calls<<" diagrams "<<Contract::diagrams
                 <<" entries "<<entries<<'\n';
    }
};
}

int main(int argc,char**argv) {
    using namespace su2;
    guard(argc==4 || argc==5,"usage: catalog basis.in wires|traces output [prefix]");
    std::ifstream f(argv[1]);
    Catalog catalog(f,argc==5?std::stoi(argv[4]):10000);
    std::string mode=argv[2];
    if(mode=="wires")catalog.direct();
    else if(mode=="traces")catalog.alternate();
    else guard(false,"mode");
    std::ofstream out(argv[3]);
    catalog.write(out);
}
