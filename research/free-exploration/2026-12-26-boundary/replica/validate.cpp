// Independent stationary initial paths, rather than a burn-in test.
#include "particles.hpp"
struct Results {
    long long n=0;
    double sum=0,sq=0;
    void add(double d){++n;sum+=d;sq+=d*d;}
    void print()const{
        double mean=sum/n,err=std::sqrt(std::max(0.,(sq/n-mean*mean)/(n-1)));
        std::cout<<" "<<mean<<" "<<err;
    }
};

int main(int argc,char** argv){
    try{
        check(argc==2,"draw count");
        int n=std::stoi(argv[1]);
        Rng r(71283161);
        std::cout<<std::setprecision(14);
        for(auto c:vector<array<double,3>>{{0,.2,.25},{.3,.1,.3},{1.6,.4,.08},
                {2.9,.2,.3},{3.13,.15,.35},{1.1,.00001,.49}}){
            double d=c[0],a=c[1],b=c[2];
            Q x=r.haar(),y=unit(x*Q{std::cos(d),std::sin(d),0,0});
            BridgeCounts cnt;
            Results stat[8];
            for(int i=0;i<n;++i){
                Q z=radial_bridge(x,y,a,b,r,cnt),q=bar(x)*z;
                check(std::abs(norm(z)-1)<1e-12,"sphere");
                double u=dot(x,z),v=dot(y,z);
                int k=0;
                for(double val:{u,v,u*u,v*v,q.y,q.z,q.y*q.y-q.z*q.z,q.y*q.z})stat[k++].add(val);
            }
            std::cout<<"bridge "<<d<<" "<<a<<" "<<b<<" "<<cnt.requests<<" "<<cnt.draws;
            for(auto& row:stat)row.print();
            std::cout<<"\n";
        }
        for(double t:{.01,.125,.5}){
            Results stat[3];
            for(int i=0;i<n;++i){
                Q x=r.haar(),z=free_step(x,t,r);
                double u=dot(x,z);
                stat[0].add(u);stat[1].add(u*u);stat[2].add(u*u*u);
            }
            std::cout<<"heat "<<t;
            for(auto& row:stat)row.print();
            std::cout<<"\n";
        }
        // Two noncommuting fields, stationary input by direct rejection.
        for(int m:{2,7}){
            Cloud cloud(m);
            vector<double> t{0,.25,.5,.75,1,1.25,1.5};
            vector<Q> x(t.size()),fields(t.size(),Q{0,0,0,0});
            vector<Q*> state;
            for(auto& q:x)state.push_back(&q);
            fields[1]=Q{1,0,0,0};
            fields[4]=Q{-.6,.8,0,0};
            Results stat[7];
            for(int i=0;i<n;++i){
                do{
                    x[0]=r.haar();
                    for(size_t j=1;j<t.size();++j)x[j]=free_step(x[j-1],.25,r);
                }while(4*r.uni()>(1+dot(fields[1],x[1]))*(1+dot(fields[4],x[4])));
                double old=dot(x[1],fields[1]);
                cloud.refresh(r,t,state,fields);
                int k=0;
                for(double val:{x[1].w,x[1].x,x[4].w,x[4].x,dot(x[1],x[4]),
                               dot(x[1],fields[1])-old,x[6].z})stat[k++].add(val);
            }
            std::cout<<"cloud "<<m;
            for(auto& row:stat)row.print();
            std::cout<<"\n";
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
