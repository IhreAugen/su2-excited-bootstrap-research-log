#pragma once
// d/ds log p_h(arccos(s)); mirrors the three images in image_log.
// Both endpoint removable singularities use Taylor limits.
double heat_slope(double theta,double h){
    double a=2*pi/h;
    double d=pi-theta;
    if(theta<1e-5)return 2/h-1./3.;
    if(d<1e-5)return -2/h+(pi*a*a*a/3-a*a)/(pi*a-1)+1./3.;
    if(d<1.e-2){
        double s=std::sinh(a*d),c=std::cosh(a*d);
        return (-2*d/h+((pi*a-1)*c-d*a*s)/(pi*s-d*c)-std::cos(d)/std::sin(d))/std::sin(d);
    }
    double b=4*pi/h;
    double t=theta;
    double u=(2*pi-t)/t*std::exp(-b*d),v=(2*pi+t)/t*std::exp(-b*(pi+t));
    double du=u*(b-1/t-1/(2*pi-t)),dv=v*(-b-1/t+1/(2*pi+t));
    return (2*t/h-1/t+std::cos(t)/std::sin(t)+(du-dv)/(1-u+v))/std::sin(t);
}
