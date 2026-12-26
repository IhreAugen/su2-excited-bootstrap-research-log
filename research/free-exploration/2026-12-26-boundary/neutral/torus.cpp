// Periodic 3D x time. Measure whole-plane correlations in the zero mode,
// equal-time fluctuations and plaquette insertion counts.
#define SU2_PATH_SAMPLER_ONLY
#include "../paths/path_mc.cpp"
#include <numeric>

struct Observables {
    int L,n;
    using Vec=vector<double>;
    Vec wt,mean,count;
    explicit Observables(int length,int steps):L(length),n(steps),
            wt(3*L*n),mean(3*L),count(3*L){}
    void record(const Sampler& chain,int row) {
        check(chain.face_count()==3*L*L*L && chain.time_points()==n,"periodic shape");
        const auto visits=chain.insertion_counts();
        std::fill(wt.begin(),wt.end(),0.);
        std::fill(mean.begin(),mean.end(),0.);
        std::fill(count.begin(),count.end(),0.);
        double second=0;
        for(int p=0;p<3*L*L*L;p++){
            int i=p/(L*L);
            count[i]+=visits[p];
            for(int j=0;j<n;j++){
                double w=chain.face_value(p,j);
                wt[n*i+j]+=w;
                second+=w*w;
            }
        }
        // Site averages. Analysis restores a factor L for a normalized mode.
        for(auto& u:wt)u/=L*L;
        for(auto& u:count)u/=L*L;
        for(int i=0;i<3*L;i++)
            mean[i]=std::accumulate(wt.begin()+i*n,wt.begin()+(i+1)*n,0.)/n;
        std::cout<<row<<","<<second/(3*L*L*L*n);
        for(double u:mean)std::cout<<","<<u;
        for(double u:count)std::cout<<","<<u;
        for(int d=0;d<=L/2;d++){
            double v=0;
            for(int i=0;i<3*L;i++){
                int j=(i/L)*L+(i+d)%L;
                for(int t=0;t<n;t++)v+=wt[i*n+t]*wt[j*n+t];
            }
            std::cout<<","<<v/(3*L*n);
        }
        std::cout<<"\n";
    }
};

int main(int argc,char** argv){
    try {
        check(argc==9,"torus L seed r grid dt burn rows initial");
        int L=std::stoi(argv[1]),n=std::stoi(argv[4]);
        int burn=std::stoi(argv[6]),rows=std::stoi(argv[7]);
        check(L>=4 && L<=64 && n>=8 && n%8==0,"size");
        Sampler chain(std::stoull(argv[2]),std::stod(argv[3]),n,std::stod(argv[5]),
                      std::stoi(argv[8])!=0,-1);
        Observables obs(L,n);
        std::cout<<std::setprecision(15);
        for(int j=1;j<=burn+rows;j++){
            chain.sweep();
            if(j>burn)obs.record(chain,j-burn);
            if(j%1000==0 || j==burn+rows){chain.report(j);std::cout.flush();}
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
    return 0;
}
