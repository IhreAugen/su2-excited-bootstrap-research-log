// Independently certify every grouping by finding an actual signed link bijection.
// A colour refinement is ONLY a search index. Isomorphism must be witnessed.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using Word=std::array<int,4>;
using Labels=std::array<int,55>;
using Color=std::uint64_t;
using Coord=std::array<int,3>;
void must(bool ok,const char* m) { if(!ok)throw std::runtime_error(m); }
int key(Coord x,int d) {return 1+d+3*((x[0]%2*3+x[1]%3)*3+x[2]%3);}
Word square(int f) {
    int d=f%3, a=(d+1)%3,b=(d+2)%3;
    Coord x{f/27,(f/9)%3,(f/3)%3};
    Coord y=x,z=x;
    ++y[a]; ++z[b];
    return {-key(x,b),key(x,a),key(y,b),-key(z,a)};
}
struct Node {
    Word word;
    int count;
    Color color;
};
struct Code {
    std::vector<Node> blocks;
    std::vector<Color> signature;
    int degree=0;
    explicit Code(const std::vector<Word>& raw) {
        degree=int(raw.size());
        std::map<Word,int> m;
        for(auto w:raw) {
            std::set<int> links;
            for(int e:w)must(e && std::abs(e)<=54 && links.insert(std::abs(e)).second,"link");
            ++m[w];
        }
        for(const auto& [w,c]:m)blocks.push_back({w,c,Color(c)});
        // Refine unsigned incidence labels by opposite-side pairs. Unsigned
        // arithmetic may wrap, but every hit is checked by an actual map.
        for(int i=0;i<4;++i){
            std::array<Color,55> h{};
            for(const auto& p:blocks) for(int e:p.word)h[std::abs(e)]+=p.color*997001+p.color*p.color+1;
            for(auto& p:blocks) {
                Color u=0,v=0;
                for(int j=0;j<4;++j){
                    Color c=h[std::abs(p.word[j])];
                    u+=c*c;
                    v+=c*h[std::abs(p.word[(j+2)%4])];
                }
                p.color=(p.color+1)*999983+u+v*19;
            }
        }
        signature={Color(degree)};
        for(const auto& p:blocks)signature.push_back(p.color);
        std::sort(signature.begin()+1,signature.end());
    }
};

bool match(const Code& source,const Code& dest,unsigned active,unsigned free,
           const Labels& image,std::uint64_t taken){
    if(!active) return !free;
    int next=0,score=-1;
    for(unsigned bits=active;bits;bits&=bits-1) {
        int i=__builtin_ctz(bits);
        int known=0;
        for(int x:source.blocks[i].word)known+=(image[std::abs(x)]!=0);
        int value=32*known+source.blocks[i].count;
        if(value>score) {score=value;next=i;}
    }
    const Node& p=source.blocks[next];
    for(unsigned bits=free;bits;bits&=bits-1) {
        int t=__builtin_ctz(bits);
        const Node& q=dest.blocks[t];
        if(q.count!=p.count || q.color!=p.color)continue;
        for(int s:{-1,1})for(int k=0;k<4;++k){
            Labels x=image;
            auto used=taken;
            bool ok=true;
            for(int j=0;j<4;++j){
                int a=p.word[j];
                int b=(a>0?1:-1)*s*q.word[(k+4+j*s)%4];
                int& z=x[std::abs(a)];
                auto flag=std::uint64_t(1)<<std::abs(b);
                if(z ? z!=b : bool(used&flag)) {ok=false;break;}
                z=b;used|=flag;
            }
            if(ok && match(source,dest,active^(1u<<next),free^(1u<<t),x,used))return true;
        }
    }
    return false;
}

void audit(std::ifstream& reps,std::ifstream& feed,std::ifstream& weights) {
    std::map<std::vector<Color>,std::vector<int>> index;
    std::vector<Code> library;
    int id,d,n;
    while(feed>>id>>d>>n) {
        must(id==int(library.size()) && !d && n>=2 && n<=14,"word ID");
        std::vector<Word> w(n);
        for(auto& cycle:w)for(int& j:cycle)must(bool(feed>>j),"word label");
        library.emplace_back(w);
        index[library.back().signature].push_back(id);
    }
    must(feed.eof(),"trailing word");
    std::vector<int> totals(library.size());
    long long tried=0,complete=0;
    int st;
    while(reps>>n>>st){
        std::vector<Word> words;
        for(int j=0;j<n;++j){
            int f;
            must(bool(reps>>f) && f>=0 && f<54,"index");
            words.push_back(square(f));
        }
        Code a(words);
        auto q=index.find(a.signature);
        must(q!=index.end(),"absent group");
        int found=-1;
        for(int i:q->second) {
            ++tried;
            unsigned mask=(1u<<a.blocks.size())-1;
            if(match(a,library[i],mask,mask,Labels{},0)){
                must(found<0,"duplicate group");
                found=i;
            }
        }
        must(found>=0 && st>0 && 288%st==0,"no bijection");
        totals[found]+=288/st; ++complete;
    }
    must(reps.eof(),"bad cell record");
    std::string header;
    std::getline(weights,header);
    must(header=="id,n,multiplicity","header");
    for(size_t i=0;i<library.size();++i) {
        char a,b;
        int k;
        must(bool(weights>>id>>a>>n>>b>>k) && a==',' && b==',' && id==int(i)
             && k>0 && n==library[i].degree && k==totals[i],"wrong signed weight");
    }
    weights>>std::ws;
    must(weights.eof(),"trailing weight");
    std::cout<<"orbits matched "<<complete<<" candidates tried "<<tried
             <<" groups verified "<<library.size()<<'\n';
}
}

int main(int argc,char** argv) {
    must(argc==4,"usage: witness reps feed.in weights.csv");
    std::ifstream src(argv[1]),dest(argv[2]),weights(argv[3]);
    must(src && dest && weights,"files");
    audit(src,dest,weights);
}
