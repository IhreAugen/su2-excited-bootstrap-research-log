#pragma once
#include "../paths/brownian.hpp"

// S^3 heat with generator Delta/4. Ratio to the first Euclidean image.
// The expression is also the survival probability of an R^3 Bessel bridge.
double survival(double u,double t){
    if(u>=pi)return 0;
    if(u<pi-1e-5){
        if(u<1e-7)return 1.; // first omitted correction at t<=1/2 is <1e-31
        double a=4*pi/t;
        if(a*(pi-u)>50)return 1.;
        return 1.-(2*pi-u)/u*std::exp(-a*(pi-u))+(2*pi+u)/u*std::exp(-a*(pi+u));
    }
    double d=pi-u;
    return (-(pi+d)*std::expm1(-4*pi*d/t)-2*d)/u;
}
double sinc(double d){return std::abs(d)<1e-5 ? 1-d*d/6 : std::sin(d)/d;}

Q free_step(Q start,double t,Rng& rng){
    check(t>0 && t<=.5,"free step duration");
    double scale=std::sqrt(.5*t);
    for(;;){
        Q v{0,scale*rng.normal(),scale*rng.normal(),scale*rng.normal()};
        double u=norm(v);
        if(u>=pi || rng.uni()>sinc(u)*survival(u,t))continue;
        Q e=sinc(u)*v;
        e.w=std::cos(u);
        return unit(start*e);
    }
}

struct BridgeCounts { long long requests=0,draws=0; };

// Match the two distances from the intermediate point to the two endpoints.
// Euclidean triangle -> spherical triangle with a uniformly random azimuth.
Q radial_bridge(Q x,Q y,double a,double b,Rng& rng,BridgeCounts& counter){
    if(a>b)return radial_bridge(y,x,b,a,rng,counter);
    check(a>0 && a+b<=.5000000001,"bridge duration");
    double d=angle(x,y);
    check(d<pi,"antipodal endpoints");
    Q axis=bar(x)*y;
    axis.w=0;
    if(d>1e-13)axis=unit(axis);
    double scale=std::sqrt(.5*a*b/(a+b));
    ++counter.requests;
    for(;;){
        ++counter.draws;
        Q v{0,scale*rng.normal(),scale*rng.normal(),scale*rng.normal()};
        if(d>1e-13)v=v+(a*d/(a+b))*axis;
        double u=norm(v),w=d<=1e-13?u:norm(v-d*axis);
        if(u+w+d>=2*pi || rng.uni()>survival(u,a)*survival(w,b))continue;
        Q dir;
        if(d<=1e-13)dir=unit(v);
        else{
            // Compute both half-angles separately to avoid cancellation.
            double ce=dot(axis,v)/u;
            Q azimuth=v-(u*ce)*axis;
            if(norm(azimuth)==0)continue;
            double den=sinc(d)*sinc(u);
            double s2=.5*(1-ce)*sinc(.5*(w+d-u))*sinc(.5*(w-d+u))/den;
            double c2=.5*(1+ce)*sinc(.5*(u+d+w))*sinc(.5*(u+d-w))/den;
            check(std::abs(s2+c2-1)<1e-6 && s2>=-1e-10 && c2>=-1e-10,"spherical triangle");
            dir=(c2-s2)*axis+2*std::sqrt(std::max(0.,s2*c2))*unit(azimuth);
        }
        Q step=std::sin(u)*dir;
        step.w=std::cos(u);
        return unit(x*step);
    }
}
