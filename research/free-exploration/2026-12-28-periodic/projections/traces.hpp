#pragma once
#include "channels.hpp"
namespace su2 {
struct Circle {
    int length;
    int w[MAX];
    void push(int value){ w[length++]=value; }
    void append(const Circle& t,bool reverse) {
        for(int j=0;j<t.length;++j)push(reverse?-t.w[t.length-1-j]:t.w[j]);
    }
};

inline long Contract::surgery() const {
    Circle loops[MAX]{};
    int count=0,zero=0;
    bool negative=false;
    for(int i=0;i<n;){
        Circle& out=loops[count++];
        out.length=0;
        int at=i;
        do {
            out.push((orientation[at]?-1:1)*(at+1));
            ++i;
            at=following[at];
        }while(at!=std::abs(out.w[0])-1);
    }
    auto insert=[&](const Circle& u){
        if(u.length)loops[count++]=u;
        else ++zero;
    };
    while(count){
        Circle u=loops[--count];
        int s=u.w[0], mate=partner[std::abs(s)-1]+1;
        int x=count,y=1;
        while(y<u.length && std::abs(u.w[y])!=mate)++y;
        Circle a{},b{};
        if(y<u.length){
            for(int k=1;k<y;++k)a.push(u.w[k]);
            for(int k=y+1;k<u.length;++k)b.push(u.w[k]);
            if((s<0)==(u.w[y]<0)){
                negative=!negative;
                a.append(b,true);
            }else insert(b);
        }else{
            for(x=0;x<count;++x){
                for(y=0;y<loops[x].length && std::abs(loops[x].w[y])!=mate;++y){}
                if(y<loops[x].length)break;
            }
            guard(x<count,"trace partner");
            Circle v=loops[x];
            loops[x]=loops[--count];
            for(int k=1;k<u.length;++k)a.push(u.w[k]);
            for(int k=1;k<v.length;++k)b.push(v.w[(k+y)%v.length]);
            a.append(b,(s<0)==(v.w[y]<0));
        }
        insert(a);
    }
    long c=1L<<(n/2+zero);
    return negative?-c:c;
}
}
