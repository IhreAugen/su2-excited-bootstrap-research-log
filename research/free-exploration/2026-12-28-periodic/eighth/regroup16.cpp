// Independent reduction of the degree-16 layers, no wave recursion, no reference
// values. Standard input gives the stream size, shard count, and four weights
// per word. Group by original id modulo 16, irrespective of the order of shards.
#include <gmpxx.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Weight = std::array<long,4>;
using Layer = std::array<mpq_class,321>;

void check(bool ok, const char* why) {
    if(!ok) throw std::runtime_error(why);
}

int main(int argc, char** argv) {
    try {
        check(argc==2, "expected heat directory");
        int n,split;
        check(bool(std::cin>>n>>split) && split>0 && n>=split && split%16==0, "layout");
        std::vector<Weight> weights(n);
        for(auto& v:weights) {
            for(long& x:v) check(bool(std::cin>>x) && x>=0, "weight");
            check((v[0] || v[1]) && v[0]>=v[2]+v[3] && v[2]%2==0, "multiplicity");
        }
        std::string line;
        check(!(std::cin>>line), "trailing weights");
        std::vector<std::array<Layer,4>> sum(16);
        for(int k=0;k<split;++k) {
            std::ostringstream name;
            name<<argv[1]<<'/'<<std::setfill('0')<<std::setw(4)<<k<<".txt";
            std::ifstream f(name.str());
            check(f.good(), "input");
            long fields=0;
            for(int i=k;i<n;i+=split) {
                check(bool(std::getline(f,line)) && !f.eof(), "short heat file");
                std::istringstream row(line);
                int index;
                check(bool(row>>index) && index==i, "stride");
                std::string entry;
                int last=0;
                mpq_class derivative=0;
                while(row>>entry) {
                    const auto colon=entry.find(':',2);
                    check(entry.substr(0,2)=="8:" && colon!=std::string::npos, "column");
                    std::string layer=entry.substr(2,colon-2);
                    int q=std::stoi(layer);
                    check(layer==std::to_string(q) && q>last && q%2==0 && 12<=q && q<=320, "energy");
                    last=q;
                    std::string value=entry.substr(colon+1);
                    mpq_class v(value,10);
                    check(v.get_den()>0 && v!=0,"value");
                    v.canonicalize();
                    check(v.get_str()==value, "fraction");
                    derivative+=q*v;
                    for(int j=0;j<4;++j) {
                        const long m=weights[i][j];
                        if(m) sum[i%16][j][q]+=m*v;
                    }
                    ++fields;
                }
                derivative/=4;
                std::cout<<"P "<<i<<' '<<derivative<<'\n';
            }
            check(!std::getline(f,line) && f.eof(), "trailing heat row");
            std::cout<<"N "<<k<<' '<<fields<<'\n';
        }
        for(int i=0;i<16;++i) {
            for(int j=0;j<4;++j) {
                for(int q=12;q<=320;q+=2) {
                    const mpq_class& c=sum[i][j][q];
                    if(c) std::cout<<"C "<<i<<' '<<j<<' '<<q<<' '<<c<<'\n';
                }
            }
        }
        check(bool(std::cout.flush()), "output");
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
