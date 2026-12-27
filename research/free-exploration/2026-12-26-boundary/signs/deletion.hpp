#pragma once
#include "../paths/brownian.hpp"

// Signed log odds divided by two in the lift actually sampled, conditional
// on a pair of SO(3) values. Use images at short times, characters at long.
double time_bias(Q x,Q y,double dt){
    check(dt>0,"nonpositive interval");
    if(dt<=1){
        return (image_log(angle(x,y),dt)-image_log(angle(x,-1*y),dt))/2;
    }
    double a=dot(x,y);
    double even=1,odd=0,prev=0,curr=1;
    for(int k=1;k<=16;++k){
        double next=2*a*curr-prev;
        prev=curr;
        curr=next;
        (k%2?odd:even)+=(k+1)*curr*std::exp(-k*(k+2)*dt/4);
    }
    check(even>std::abs(odd),"character tail");
    return std::atanh(odd/even);
}

// For |tanh J|=r, write 1+r*s = (1-r^(1-alpha)) +
// r^(1-alpha) (1+r^alpha*s) in the sign satisfying the edge.
// Return the probability of the second term given the observed lift.
double keep(double J,double alpha){
    if(J==0)return 0;
    const double f=std::abs(J);
    const double r=std::tanh(f);
    if(!r)return 0;
    // expm1 avoids loss at r near 1 for a lift opposing the edge.
    const double log_r=(f<1?std::log(r):std::log1p(-2/(1+std::exp(2*f))));
    const double w=std::exp((1-alpha)*log_r);
    if(J>0)return w*(1+std::exp(alpha*log_r))/(1+r);
    return log_r==0?alpha:w*std::expm1(alpha*log_r)/std::expm1(log_r);
}

struct Sets {
    vector<int> link,vertices,reads;
    Sets(int n,int roots):link(n),vertices(n,1),reads(n,0){
        for(int i=0;i<n;++i){link[i]=i; reads[i]=(i<roots);}
    }
    int head(int i){
        while(link[i]!=i){
            link[i]=link[link[i]];
            i=link[i];
        }
        return i;
    }
    void join(int i,int j){
        i=head(i);
        j=head(j);
        if(i==j)return;
        if(vertices[i]<vertices[j])std::swap(i,j);
        link[j]=i;
        reads[i]+=reads[j];
        vertices[i]+=vertices[j];
    }
};
