// The second method computes both wavefunctions and contracts their common links.
// Build with periods/compute.py's odd split in the temporary include directory.
#define SU2_MOMENT_KERNEL_ONLY
#include "moments_uneven.cpp"

namespace {
class OneSided {
    using List=std::vector<Q>;
    // Work at full degree in the overlap marker z. Compute [log N]_I using
    // a derivative in one face variable, and a separately expanded 1/N.
    static void accumulate(List &out,const List &a,const List &b,int coefficient) {
        for(size_t k=0;k<a.size();++k) if(a[k]!=0)
            for(size_t h=0;h<b.size();++h) if(b[h]!=0)
                out[k+h]+=coefficient*a[k]*b[h];
    }
public:
    static void process(int row,int n,const std::map<Word,int> &input) {
        Solver s;
        Q p=s.calculate(0,input);
        const int last=int(s.nodes.size())-1;
        check(!s.nodes[last].odd && s.nodes[last].total==n,"odd multiset");
        std::vector<List> N(last+1),cofactor(last+1);
        N[0]={1};
        cofactor[0]={1};
        for(int id=1;id<=last;++id) {
            const Node &k=s.nodes[id];
            if(k.odd) continue;
            N[id].resize(k.total+1);
            cofactor[id].resize(k.total+1);
            for(int a:s.parts(id)) if(a!=0 && a!=id) {
                const int b=id-a;
                Mask edges=s.nodes[a].use & s.nodes[b].use;
                if(!edges) continue;
                int j=s.nodes[a].total;
                // A nonempty side projected on no edge has zero mean.
                const auto &first=s.state(a,edges);
                const auto &second=s.state(b,edges);
                N[id][j]+=s.inner(first,second);
            }
            for(int a:s.parts(id)) if(a!=0 && !s.nodes[a].odd)
                accumulate(cofactor[id],N[a],cofactor[id-a],-1);
        }
        List result(n+1);
        for(int a:s.parts(last)) if(!s.nodes[a].odd && s.nodes[a].digits.front())
            accumulate(result,N[a],cofactor[last-a],s.nodes[a].digits.front());
        check(result[0]==0 && result[n]==0,"one-sided constant");
        std::cout<<row<<" "<<p;
        for(int j=1;j<=n/2;++j) {
            check(result[j]==result[n-j],"Hermitian symmetry");
            result[j]/=s.nodes[last].digits.front();
            std::cout<<" "<<result[j];
        }
        std::cout<<std::endl;
    }
};
} // namespace

int main() {
    int row,len,n;
    while(std::cin>>row) {
        check(bool(std::cin>>len>>n) && len==0 && row>=0 && n>=2 && n<=14,"input");
        std::map<Word,int> input;
        for(int i=0;i<n;++i) {
            Word face;
            Mask used=0;
            for(int j=0;j<4;++j) {
                int e;
                check(bool(std::cin>>e) && e && e>=-60 && e<=60,"edge");
                Mask bit=Mask(1)<<std::abs(e);
                check(!(used&bit),"repeated");
                used|=bit;
                face+=encode(e);
            }
            ++input[clean(face)];
        }
        OneSided::process(row,n,input);
    }
    return std::cin.eof()?0:2;
}
