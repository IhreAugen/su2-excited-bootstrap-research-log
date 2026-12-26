#pragma once
// Quaternion, heat kernel and geodesic proposals shared by two path experiments.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using std::array;
using std::vector;
constexpr double pi = 3.14159265358979323846;
struct Q {
    double w=1, x=0, y=0, z=0;
};
Q operator+(Q a, Q b){ return {a.w+b.w,a.x+b.x,a.y+b.y,a.z+b.z}; }
Q operator-(Q a, Q b){ return {a.w-b.w,a.x-b.x,a.y-b.y,a.z-b.z}; }
Q operator*(double s, Q a){ return {s*a.w,s*a.x,s*a.y,s*a.z}; }
Q bar(Q a){ return {a.w,-a.x,-a.y,-a.z}; }
Q operator*(Q a, Q b){
    return {a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z,
            a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y,
            a.w*b.y+a.y*b.w+a.z*b.x-a.x*b.z,
            a.w*b.z+a.z*b.w+a.x*b.y-a.y*b.x};
}
double dot(Q a, Q b){ return a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z; }
double norm(Q a){ return std::sqrt(dot(a,a)); }
Q unit(Q a){return (1/norm(a))*a;}
void check(bool ok, const std::string& why){ if(!ok) throw std::runtime_error(why); }
double angle(Q x, Q y){ return 2*std::atan2(norm(x-y),norm(x+y)); }

struct Rng {
    std::mt19937_64 engine;
    std::normal_distribution<double> gaussian;
    explicit Rng(uint64_t seed): engine(seed) {}
    double uni(){return (double(engine() >> 12)+0.5)*0x1p-52;}
    int index(int n){return int(uni()*n);}
    double normal(){return gaussian(engine);}
    Q haar(){return unit({normal(),normal(),normal(),normal()});}
    bool accept(double log_ratio){
        check(std::isfinite(log_ratio),"nonfinite log ratio");
        return log_ratio>=0 || std::log(uni())<log_ratio;
    }
};

double log_jac(double x){
    if(x<1e-4) return x*x*(1.0/6+x*x/180);
    return std::log(x/std::sin(x));
}
// log p_t(theta) minus log(2 sqrt(pi) exp(t/4) / t^(3/2)).
// t <= 1. Leading image, its reflection at pi, and the first positive image.
// The omitted next pair is below double precision on this time range.
double image_log(double x, double t){
    check(t>0 && t<=1.0000001, "heat time out of range");
    if(x<1e-7){
        double b=4*pi*pi/t;
        return -x*x/t+log_jac(x)+(b<700?std::log1p(2*(1-2*b)*std::exp(-b)):0.);
    }
    if(x>pi-1e-5){
        double d=std::max(0.,pi-x);
        double a=4*pi/t;
        double tail=d==0?pi*a-2:((-std::expm1(-a*d))*(pi+d)-2*d)/std::sin(d);
        return -x*x/t+std::log(tail);
    }
    double minus=(2*pi-x)/x*std::exp(-4*pi*(pi-x)/t);
    double plus=(2*pi+x)/x*std::exp(-4*pi*(pi+x)/t);
    return -x*x/t+log_jac(x)+std::log1p(plus-minus);
}
struct Bridge {
    Q x,y,center;
    double a,b,s,base;
    Bridge(Q left,Q right,double dt_left,double dt_right):
           x(left),y(right),a(dt_left),b(dt_right),s(a*b/(a+b)){
        double d=angle(x,y);
        if(d<1e-10) center=unit(b*x+a*y);
        else if(d>pi-1e-10) center=x; // measure-zero ambiguity of the geodesic
        else center=unit(std::sin(d*b/(a+b))*x+std::sin(d*a/(a+b))*y);
        base=image_log(d,a+b);
    }
    // Push the tangent Gaussian forward by the exponential map on the pi ball.
    // Outside the ball keep the current chain state; do not resample the draw.
    bool propose(Rng& r, Q& z) const {
        double f=std::sqrt(s/2);
        Q tangent{0,f*r.normal(),f*r.normal(),f*r.normal()};
        double u=norm(tangent);
        if(u>=pi) return false;
        Q step=(u==0?1:std::sin(u)/u)*tangent;
        step.w=std::cos(u);
        z=unit(center*step);
        return true;
    }
    double correction(Q z) const {
        double u=angle(z,center);
        return image_log(angle(x,z),a)+image_log(angle(y,z),b)-base+
               u*u/s-2*log_jac(u);
    }
};
