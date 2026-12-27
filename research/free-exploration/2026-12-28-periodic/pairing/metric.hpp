// Bilinear Haar form on harmonic brackets. No conjugation of its two arguments.
#pragma once
#include "components.hpp"
namespace spin {
struct BracketForm {
    Series<Q> table;

    // Average the two sets of symmetric-tensor contractions independently.
    Q endpoints(const Term& z) {
        if(z.empty())return 1;
        if(auto p=table.find(z);p!=table.end())return p->second;
        int u=a(z.front()),v=b(z.front());
        insist(u<Tag,"unmatched second wave");
        Q t=0;
        int n=0;
        for(size_t j=0;j<z.size();++j) {
            const int r=a(z[j]), s=b(z[j]);
            if(r!=u+Tag && s!=u+Tag)continue;
            ++n;
            Term next(z.begin()+1,z.end());
            if(!j) t+=2*endpoints(next);
            else {
                next.erase(next.begin()+(j-1));
                const int w=r^s^(u+Tag);
                int sign=append(next,v,w);
                if(!sign)continue;
                if(s==u+Tag)sign=-sign;
                std::sort(next.begin(),next.end());
                if(sign>0)t+=endpoints(next);
                else t-=endpoints(next);
            }
        }
        insist(n>0 && n<=8,"unmatched first wave");
        t/=n;
        if(table.size()>=80000)table.clear();
        table.emplace(z,t);
        return t;
    }
};
using Metric=MetricByParts<BracketForm>;
}
