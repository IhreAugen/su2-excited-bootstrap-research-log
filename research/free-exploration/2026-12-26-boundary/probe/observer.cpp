// Extra measurements on the uniform SU(2) process. Uses the same continuum-time update.
#define SU2_PATH_SAMPLER_ONLY
#include "../paths/path_mc.cpp"
#include <numeric>

constexpr int scales[]={1,2,3,4,6,8};
constexpr int gaps[]={0,1,2,3,4,6,8,12,16};

struct Probe {
    int L,V,N,n;
    vector<int> to;
    vector<Q> q,corner;
    using Row=vector<double>;
    Probe(int l,int count):L(l),V(l*l*l),N(3*V),n(count),to(N),q(n*N),corner(n*V){
        for(int x=0;x<V;x++)for(int j=0;j<3;j++){
            int a=j==0?L*L:(j==1?L:1);
            to[3*x+j]=x+a-(x/a%L==L-1?L*a:0);
        }
    }
    Row get(const Sampler& s){
        Row w(n);
        for(int j=0;j<n;j++){
            for(int e=0;e<N;e++){
                q[j*N+e]=s.link_value(e,j);
                w[j]+=s.face_value(e,j);
            }
            w[j]/=N;
            for(int x=0;x<V;x++){
                int a=3*x,b=3*to[a]+1,c=3*to[b]+2;
                corner[j*V+x]=q[j*N+a]*q[j*N+b]*q[j*N+c];
            }
        }
        return w;
    }
    // D is the covariant adjacency between two rows. The columns below equal
    // I.DI/6, I.(D^2-6)I/30, I.(D^3-11D)I/150 with normalized vertex sum.
    array<Row,4> walk(int h,Row& local) const{
        vector<Q> a(V);
        array<Row,4> out;
        for(auto& r:out)r.resize(n);
        for(int j=0;j<n;j++){
            int k=(j+h)%n;
            const Q* X=&q[j*N];
            const Q* Y=&q[k*N];
            std::fill(a.begin(),a.end(),Q{0,0,0,0});
            for(int e=0;e<N;e++){
                int v=e/3,u=to[e];
                a[v]=a[v]+X[e]*bar(Y[e]);
                a[u]=a[u]+bar(X[e])*Y[e];
            }
            double b1=0,b2=0,b3=0,c=0;
            for(int v=0;v<V;v++){
                b1+=a[v].w;
                b2+=dot(a[v],a[v]);
                local[j*V+v]=dot(corner[j*V+v],corner[k*V+v]);
                c+=local[j*V+v];
            }
            for(int e=0;e<N;e++)b3+=2*dot(a[e/3],X[e]*a[to[e]]*bar(Y[e]));
            out[0][j]=b1/(6*V);
            out[1][j]=(b2-6*V)/(30*V);
            out[2][j]=(b3-11*b1)/(150*V);
            out[3][j]=c/V;
        }
        return out;
    }
    void brute(const array<Row,4>& out,int h)const{
        double err=0;
        for(int j:{0,1,n-1}){
            vector<double> r(3);
            auto visit=[&](auto&& self,int x,int d,int prev,Q a,Q b)->void {
                if(d==3)return;
                for(int u=0;u<3;u++)for(int sign:{1,-1}){
                    if(prev==-sign*(u+1))continue;
                    int y=x;
                    for(int z=0;z<(sign==1?1:L-1);z++)y=to[3*y+u];
                    int e=3*(sign==1?x:y)+u;
                    auto get=[&](int t){auto z=q[(t%n)*N+e];return sign==1?z:bar(z);};
                    Q c=a*get(j),f=b*get(j+h);
                    r[d]+=dot(c,f);
                    self(self,y,d+1,sign*(u+1),c,f);
                }
            };
            for(int x=0;x<V;x++)visit(visit,x,0,0,Q{},Q{});
            for(int d=0,k=6;d<3;d++,k*=5)err=std::max(err,std::abs(out[d][j]-r[d]/(k*V)));
        }
        check(err<1.e-11,"nonbacktracking brute");
        std::cerr<<"brute "<<h<<" all directions max error "<<err<<"\n";
    }
    void record(const Sampler& s,int i){
        Row y=get(s),local(V*n);
        auto mean=[&](const Row& w){return std::accumulate(w.begin(),w.end(),0.)/w.size();};
        auto lag=[&](const Row& a,const Row& b,int k){
            double r=0;
            int m=int(a.size());
            for(int j=0;j<m;j++)r+=a[j]*b[(j+k)%m];
            return r/m;
        };
        auto col=[](double x){std::cout<<","<<x;};
        std::cout<<i;
        col(mean(y));
        for(int g:gaps)col(lag(y,y,g));
        for(int h:scales){
            auto a=walk(h,local);
            if(i==1)brute(a,h);
            for(const auto& w:a){
                col(mean(w));
                for(int g:gaps)col(.5*(lag(w,y,h+g)+lag(y,w,g)));
                for(int g:gaps)col(lag(w,w,h+g));
            }
            for(int g:gaps)col(lag(local,local,(h+g)*V));
        }
        std::cout<<"\n";
    }
};

int main(int argc,char** argv){
    try{
        check(argc==9,"probe L seed r grid dt burn rows initial");
        int L=std::stoi(argv[1]),n=std::stoi(argv[4]);
        int burn=std::stoi(argv[6]),rows=std::stoi(argv[7]);
        check(n>=64 && L>=6 && L<=32,"observation sizes");
        Sampler s(std::stoull(argv[2]),std::stod(argv[3]),n,std::stod(argv[5]),
                  std::stoi(argv[8])!=0,-1);
        Probe p(L,n);
        check(s.face_count()==p.N,"shape");
        std::cout<<std::setprecision(15);
        for(int j=1;j<=burn+rows;j++){
            s.sweep();
            if(j>burn)p.record(s,j-burn);
            if(j%500==0 || j==burn+rows){s.report(j);std::cout.flush();}
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
