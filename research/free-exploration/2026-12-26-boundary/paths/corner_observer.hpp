// Uses only the stored anchor values, with no draws from the sampler.
// Input order: plane, corner, directed outgoing y and z and the sign
// of the frozen completion of the corresponding two-link tangential face.
struct PairLabel {int plane, corner, y, z, sign;};

struct CornerObserver {
    vector<PairLabel> pairs;
    vector<double> profile, end_profile;
    int n=0;
    void initialize(int steps, double dt, bool periodic){
        n=steps;
        for(int i=0;i<12;i++){
            PairLabel p;
            std::cin>>p.plane>>p.corner>>p.y>>p.z>>p.sign;
            check(std::cin && p.plane==i/4 && p.corner==i%4,"corner order");
            pairs.push_back(p);
        }
        double s=0;
        for(int j=0;j<n;j++){
            double x=0.75*dt*(periodic?std::min(j,n-j):j);
            // exp(-x)*K1(x) up to an overall constant.
            profile.push_back((3+3*x+x*x)*std::exp(-2*x));
            double t=0.75*dt*j;
            end_profile.push_back(std::exp(-t)*(1-std::exp(-2*t)));
            s+=end_profile.back();
        }
        for(auto& val:end_profile)val/=s;
    }
    Q outgoing(const vector<vector<Node*>>& anchor,int i,int j) const{
        Q out=anchor[std::abs(i)-1][j]->q;
        return i>0?out:bar(out);
    }
    void measure(const vector<vector<Node*>>& anchor,int sweep,double density) const {
        std::cout<<sweep<<","<<density;
        vector<Q> y(n),z(n);
        for(const auto& p:pairs){
            Q eq{0,0,0,0},ker{0,0,0,0},yy{0,0,0,0},zz{0,0,0,0};
            for(int j=0;j<n;j++){
                y[j]=outgoing(anchor,p.y,j);
                z[j]=outgoing(anchor,p.z,j);
                eq=eq+bar(y[j])*z[j];
                yy=yy+end_profile[j]*y[j];
                zz=zz+end_profile[j]*z[j];
            }
            double norm=0;
            for(int j=0;j<n;j++){
                Q temp{0,0,0,0};
                for(int k=0;k<n;k++){
                    double w=profile[std::abs(j-k)];
                    temp=temp+w*z[k]; norm+=w;
                }
                ker=ker+bar(y[j])*temp;
            }
            for(Q q:{(double(p.sign)/n)*eq,(p.sign/norm)*ker,yy,zz}){
                std::cout<<","<<q.w<<","<<q.x<<","<<q.y<<","<<q.z;
            }
        }
        std::cout<<"\n";
    }
    void header() const {
        std::cout<<"sweep,NoverTP";
        for(const auto& p:pairs)for(auto word:{"equal","kernel","y","z"})for(char c: {'w','x','y','z'})
            std::cout<<","<<p.plane<<"_"<<p.corner<<"_"<<word<<"_"<<c;
        std::cout<<"\n";
    }
};
