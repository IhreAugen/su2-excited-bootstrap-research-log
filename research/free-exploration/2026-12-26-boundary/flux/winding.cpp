// Straight and once deformed spatial Wilson lines in the original time unit.
#define SU2_PATH_SAMPLER_ONLY
#include "../paths/path_mc.cpp"
#include <numeric>
constexpr int D[]={0,1,2,3,4,5,6,7,8,10,12,16,20,24,32};
// Average over time origins and the component index. The second vector
// starts at "skip" before the wrap and at zero after the wrap.
double ring_lag(const vector<double>& a,const vector<double>& b,size_t skip,bool test){
    size_t len=a.size();
    check(len==b.size() && skip<len,"lag shape");
    double result=(std::inner_product(a.begin(),a.end()-skip,b.begin()+skip,0.)+
                   std::inner_product(a.end()-skip,a.end(),b.begin(),0.))/len;
    if(test){
        long double exact=0;
        for(size_t j=0;j<len;j++)exact+=(long double)a[j]*b[(j+skip)%len];
        check(std::abs(result-exact/len)<1.e-11,"circular lag");
    }
    return result;
}

struct Lines{
    int L,n,V,M;
    array<int,3> step;
    vector<Q> q;
    vector<double> P,X,Y,B,H,A,adj;
    Lines(int l,int t):L(l),n(t),V(l*l*l),M(3*l*l),
         step{l*l,l,1},q(3*V),P(n*M),X(n*M),Y(n*M),B(n*M),H(n*3),A(n*3),adj(n*M){}
    int move(int x,int a,int sign)const{
        int i=x/step[a]%L;
        return x+step[a]*((i+sign+L)%L-i);
    }
    // All three orientations. B is averaged over the four oriented transverse
    // detours at every link. Insert their sum by a first-order product rule.
    double links(const Sampler& s,bool test){
        double avg=0,err=0;
        for(int t=0;t<n;t++){
            for(int i=0;i<3*V;i++){
                q[i]=s.link_value(i,t);
                avg+=s.face_value(i,t);
            }
            for(int a=0;a<3;a++){
                int b=(a+1)%3,c=(a+2)%3;
                int base=(3*t+a)*L*L;
                double ph=0,pa=0;
                for(int u=0;u<L;u++)for(int v=0;v<L;v++){
                    int j=base+u*L+v;
                    int x=step[b]*u+step[c]*v;
                    Q y,z{0,0,0,0};
                    for(int k=0;k<L;k++){
                        int w=x+k*step[a],next=move(w,a,1);
                        Q staple{0,0,0,0};
                        for(int r:{b,c}){
                            int w1=move(w,r,-1);
                            staple=staple+q[3*w+r]*q[3*move(w,r,1)+a]*bar(q[3*next+r]);
                            staple=staple+bar(q[3*w1+r])*q[3*w1+a]*q[3*move(next,r,-1)+r];
                        }
                        z=z*q[3*w+a]+y*staple;
                        y=y*q[3*w+a];
                    }
                    P[j]=y.w;
                    B[j]=z.w/(4*L);
                    adj[j]=(4*P[j]*P[j]-1)/3;
                    ph+=P[j];
                    pa+=B[j];
                    if(test && t==0){
                        auto walk=[&](int k,int dir,int h){
                            int w=x;
                            Q val;
                            auto hop=[&](int r,int sg){
                                int next=move(w,r,sg);
                                val=val*(sg==1?q[3*w+r]:bar(q[3*next+r]));
                                w=next;
                            };
                            for(int d=0;d<L;d++){
                                if(d==k)hop(dir,h);
                                hop(a,1);
                                if(d==k)hop(dir,-h);
                            }
                            check(w==x,"line closure");
                            return val.w;
                        };
                        err=std::max(err,std::abs(P[j]-walk(-1,b,1)));
                        double sum=0;
                        for(int k=0;k<L;k++)for(int r:{b,c})for(int h:{1,-1})sum+=walk(k,r,h);
                        err=std::max(err,std::abs(B[j]-sum/(4*L)));
                    }
                }
                H[3*t+a]=ph/L;
                A[3*t+a]=pa/L;
                for(int u=0;u<L;u++)for(int v=0;v<L;v++){
                    int j=base+u*L+v;
                    X[j]=P[base+(u+1)%L*L+v];
                    Y[j]=P[base+u*L+(v+1)%L];
                }
            }
        }
        if(test){
            std::cerr<<"explicit straight and detoured paths "<<3*L*L*(4*L+1)<<" error "<<err<<"\n";
            check(err<1.e-12,"detour recurrence");
        }
        return avg/(3*V*n);
    }
    void measure(const Sampler& s,int i){
        double w=links(s,i==1);
        auto mean=[](const vector<double>& x){return std::accumulate(x.begin(),x.end(),0.)/x.size();};
        auto lag=[&](const vector<double>& a,const vector<double>& b,int t){
            return ring_lag(a,b,a.size()/n*t,i==1);
        };
        std::cout<<i<<","<<w<<","<<mean(P)<<","<<mean(B)<<","<<mean(adj);
        for(int d:D){
            std::cout<<","<<lag(P,P,d)<<","<<.5*(lag(P,B,d)+lag(B,P,d))<<","<<lag(B,B,d)
                     <<","<<.25*(lag(P,X,d)+lag(P,Y,d)+lag(X,P,d)+lag(Y,P,d))
                     <<","<<lag(H,H,d)<<","<<.5*(lag(H,A,d)+lag(A,H,d))<<","<<lag(A,A,d)
                     <<","<<lag(adj,adj,d);
        }
        if(i==1)std::cerr<<"all circular lags checked\n";
        std::cout<<"\n";
    }
};
int main(int argc,char** argv){
    try{
        check(argc==9,"winding L seed r grid dt burn rows initial");
        int L=std::stoi(argv[1]),n=std::stoi(argv[4]);
        int burn=std::stoi(argv[6]),rows=std::stoi(argv[7]);
        check(n>=64 && L>=6 && L<=32,"sizes");
        Sampler s(std::stoull(argv[2]),std::stod(argv[3]),n,std::stod(argv[5]),
                  std::stoi(argv[8])!=0,-1);
        vector<double> a(15),b(15);
        a[0]=1; a[12]=2; b[3]=3; b[0]=4;
        check(ring_lag(a,b,3,true)==11./15,"two impulses");
        Lines p(L,n);
        check(s.face_count()==3*p.V,"shape");
        std::cout<<std::setprecision(15);
        for(int j=1;j<=burn+rows;j++){
            s.sweep();
            if(j>burn)p.measure(s,j-burn);
            if(j%500==0 || j==burn+rows){s.report(j);std::cout.flush();}
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
