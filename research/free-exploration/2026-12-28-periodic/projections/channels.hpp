// Haar bilinear form with an electric projection. A pair of insertions
// on the same link contributes one Kronecker delta in four real coordinates.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#include <gmpxx.h>

namespace su2 {
using Q=mpq_class;
using Word=std::vector<int>;
using Loops=std::vector<Word>;
using Mask=std::uint64_t;
using Int=__int128;
inline void guard(bool condition,const char* what){
    if(!condition)throw std::runtime_error(what);
}
constexpr int MAX=28;  // two products, each at most 6+4+4 slots
constexpr int DEG=6*MAX/2; // 4h <= sum n(n+2), n<=4, total n<=14
using Exact=std::array<Q,DEG+1>;
struct Table {
    int den=1;
    int coefficient[3][5]{};
};

inline Q haar(int slots) {
    guard(!(slots&1),"odd moment");
    Q c=1;
    for(int k=2;k<=slots;k+=2)c/=k+2;
    return c;
}

using Row=std::array<Q,5>;
inline Row heat(int l,int r,int pairs) {
    // For a fixed pairing with 'pairs' contractions internal to the
    // left argument, evolve its coefficient by the spherical heat equation.
    Row z{};
    z[l]=haar(l+r);
    if(pairs) {
        auto x=heat(l-2,r,pairs-1);
        for(int i=l-2;i>=0;i-=2) {
            z[i]=2*pairs*x[i]/(l*(l+2)-i*(i+2));
            z[l]-=z[i];
        }
    }
    return z;
}

inline Row harmonic(int l,int r,int pairs) {
    // Direct trace removal from a Cartesian tensor of degree 0..4.
    Row z{};
    z[l]=haar(l+r);
    if(l==2 && pairs)z[0]=haar(r)/4;
    if(l==3 && pairs)z[1]=haar(r+1)/6;
    if(l==4 && pairs) {
        if(pairs==2)z[0]=haar(4)*haar(r);
        z[2]=pairs*(haar(r+2)-(pairs==2?haar(r)/4:Q(0)))/8;
    }
    for(int j=0;j<l;++j)z[l]-=z[j];
    return z;
}

struct Channels {
    Table data[5][5];
    Channels(){
        for(int l=0;l<=4;++l)for(int r=l;r<=4;r+=2){
            auto& cell=data[l][r];
            for(int m=0;2*m<=l;++m){
                Row s=heat(l,r,m);
                guard(s==harmonic(l,r,m),"harmonic weight");
                for(const auto& a:s)cell.den=std::lcm(cell.den,int(a.get_den().get_si()));
            }
            for(int m=0;2*m<=l;++m){
                auto s=harmonic(l,r,m);
                for(int j=0;j<=l;++j) {
                    Q y=s[j]*cell.den;
                    guard(y.get_den()==1 && y>=-40 && y<=40,"scaled harmonic");
                    cell.coefficient[m][j]=int(y.get_num().get_si());
                }
            }
        }
    }
};
inline const Channels channels{};

struct Occurrences {
    int n=0;
    int left=0;
    int pos[8]{};
    const Table* table=nullptr;
};

struct Contract {
    int n=0,faces=0;
    int preceding[MAX]{},following[MAX]{},orientation[MAX]{},partner[MAX]{};
    int trace[2*MAX]{};
    Occurrences edge[MAX]{};
    std::array<int,55> location{};
    int slots[14]{};
    int used=0,free=0;
    Int sums[128]{}; // product of 1+floor(min(l,r)/2) <= 2^floor(28/4)
    long denominator=1;
    int cases=1;
    static inline std::uint64_t diagrams=0;

    void put(const Word& w,bool left) {
        int start=n,length=int(w.size());
        guard(length>0 && start+length<=MAX,"length");
        for(int x:w){
            int e=std::abs(x);
            guard(e && e<=54,"edge");
            if(!location[e]) location[e]=++faces;
            Occurrences& f=edge[location[e]-1];
            guard(f.n<8,"occupancy");
            f.pos[f.n++]=n;
            f.left+=int(left);
            orientation[n]=(x<0);
            int t=start+(n+1-start)%length;
            following[n]=t;
            preceding[t]=n;
            trace[2*n+1]=2*t;
            trace[2*t]=2*n+1;
            ++n;
        }
    }
    // Pair matrices using sum e_ab e_cd = 2 epsilon_ac epsilon_bd
    // or sum e_ab (e^dagger)_cd = 2 delta_ad delta_bc.
    long wires() const {
        Mask unseen=(Mask(1)<<(2*n))-1;
        int sign=0,loops=0;
        while(unseen) {
            ++loops;
            int first=__builtin_ctzll(unseen),u=first,colour=0;
            do {
                int i=u/2,j=partner[i];
                bool same=orientation[i]==orientation[j];
                int v=2*j+((u&1)^(!same));
                if(same) {
                    sign^=colour^(i>j);
                    colour^=1;
                }
                unseen&=~((Mask(1)<<u)|(Mask(1)<<v));
                u=trace[v];
            } while(u!=first);
            if(colour)return 0;
        }
        long c=1L<<(n/2+loops);
        return sign?-c:c;
    }

    // Independent contraction. Work with ordered traces, not the two
    // spin indices of each occurrence. Merge or split the marked loops.
    long surgery() const;

    void prepare(){
        guard(n%2==0,"even total");
        for(int e=0;e<faces;++e){
            auto& f=edge[e];
            int l=f.left,r=f.n-f.left;
            guard(l<=4 && r<=4 && !(f.n%2),"paired parity");
            // Occurrences of the smaller side come first.
            if(l>r){
                std::rotate(f.pos,f.pos+l,f.pos+f.n);
                std::swap(l,r);
            }
            f.left=l;
            f.table=&channels.data[l][r];
            guard(denominator<=((1L<<56)/f.table->den),"denominator bound");
            denominator*=f.table->den;
            if(f.n==2){
                int i=f.pos[0],j=f.pos[1];
                partner[i]=j;partner[j]=i;
            }else{
                slots[used++]=e;
                cases*=1+l/2;
            }
        }
        guard(cases<=128,"pattern bound");
    }

    template<bool second>
    void pair(int at,unsigned bits,int code,int inner){
        if(at==used) {
            ++diagrams;
            sums[code]+=second?surgery():wires();
            return;
        }
        const auto& f=edge[slots[at]];
        if(!bits){
            int next=at+1;
            int degrees=1+f.left/2;
            unsigned g=(next==used)?0u:(1u<<edge[slots[next]].n)-1;
            pair<second>(next,g,code*degrees+inner,0);
            return;
        }
        int a=__builtin_ctz(bits);
        int i=f.pos[a];
        bits^=1u<<a;
        for(unsigned rest=bits;rest;rest&=rest-1) {
            int b=__builtin_ctz(rest);
            int j=f.pos[b];
            partner[i]=j;partner[j]=i;
            pair<second>(at,bits^(1u<<b),code,inner+(b<f.left));
        }
    }
    template<bool second>
    void collect(Exact& out,int multiplier){
        prepare();
        unsigned rest=used?(1u<<edge[slots[0]].n)-1:0;
        pair<second>(0,rest,0,0);
        int base=0;
        for(int e=0;e<faces;++e)if(edge[e].n==2)base+=3*edge[e].left;
        std::array<Int,DEG+1> total{};
        for(int code=0;code<cases;++code)if(sums[code]){
            int k=code,high=base;
            std::array<Int,DEG+1> poly{};
            poly[base]=sums[code];
            for(int m=used-1;m>=0;--m){
                const auto& f=edge[slots[m]];
                int radix=1+f.left/2;
                const int* row=f.table->coefficient[k%radix];
                k/=radix;
                std::array<Int,DEG+1> q{};
                for(int j=f.left;j>=0;j-=2)if(row[j]) {
                    int h=j*(j+2);
                    for(int i=base;i<=high;++i)q[i+h]+=row[j]*poly[i];
                }
                high+=f.left*(f.left+2);
                poly=q;
            }
            for(int h=base;h<=high;++h)total[h]+=poly[h];
        }
        for(int h=base;h<=DEG;++h)if(total[h]){
            Int a=total[h];
            bool neg=a<0;
            if(neg)a=-a;
            mpz_class z;
            mpz_import(z.get_mpz_t(),1,1,sizeof(a),0,0,&a);
            Q delta(z,denominator);
            delta.canonicalize();
            out[h]+=delta*(neg?-multiplier:multiplier);
        }
    }
};
}
