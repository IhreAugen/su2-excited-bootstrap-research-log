// Independent endpoint pairing by polynomial expansion at (1,z).
#pragma once
#include "components.hpp"
namespace spin {
using Exponents=std::vector<unsigned char>;
using Expansion=std::map<Exponents,mpz_class>;

struct Coordinates {
    Series<Q> table;

    static Expansion polynomial(const Term& z,int side,int n){
        Expansion values;
        values[Exponents(n+1)]=1;
        for(auto e:z)if((a(e)>>7)==side){
            insist((b(e)>>7)==side,"colour mismatch");
            Expansion next;
            for(const auto& [word,count]:values)if(count!=0){
                auto t=word;
                ++t[b(e)%Tag];
                next[t]+=count;
                --t[b(e)%Tag];
                ++t[a(e)%Tag];
                next[t]-=count;
            }
            values.swap(next);
        }
        return values;
    }

    Q endpoints(const Term& z){
        if(auto p=table.find(z);p!=table.end())return p->second;
        int n=0;
        for(auto e:z)n=std::max(n,b(e)%Tag);
        Exponents total(n+1);
        for(auto e:z)if(a(e)<Tag){++total[a(e)];++total[b(e)];}
        auto lhs=polynomial(z,0,n);
        auto rhs=polynomial(z,1,n);
        Q result=0;
        for(const auto& [power,m]:lhs)if(m!=0){
            Exponents complement=total;
            mpz_class den=1;
            for(int k=1;k<=n;++k){
                complement[k]-=power[k];
                if(power[k]%2)den=-den;
                for(int i=1;i<=power[k];++i){
                    den*=total[k]+1-i;
                    den/=i;
                }
            }
            auto hit=rhs.find(complement);
            if(hit==rhs.end())continue;
            Q term(m*hit->second,den);
            term.canonicalize();
            result+=term;
        }
        if(table.size()>80000)table.clear();
        table.emplace(z,result);
        return result;
    }
};
using Metric=MetricByParts<Coordinates>;
}
