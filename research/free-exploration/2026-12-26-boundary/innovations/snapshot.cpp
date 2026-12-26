// A separate Strang time-grid experiment for a one-time inequality.
// The magnetic-weight discretization is explicit. It does not enter any
// of the rational checks or the continuous-time event sampler.
#include "../paths/brownian.hpp"
#include <string>
constexpr int PIN = 1000000;
const Q zero{0,0,0,0};
const Q E[3]={{0,1,0,0},{0,0,1,0},{0,0,0,1}};
using Row=vector<Q>;
using V=vector<double>;

double sumprod(const V& x,const V& y){
    double a=0;
    for(size_t i=0;i<x.size();++i) a+=x[i]*y[i];
    return a;
}
Q directed(const Row& u,int e){
    Q q=(std::abs(e)==PIN?E[0]:u[std::abs(e)-1]);
    return e<0?bar(q):q;
}
void require_read(){
    check(bool(std::cin),"truncated geometry");
}

#include "../paths/slope.hpp"

struct Staple {
    int sign;
    bool forward;
    vector<int> seq;
    Q field(const Row& u) const{
        Q t;
        for(int e:seq)t=t*directed(u,e);
        return sign*(forward?bar(t):t);
    }
};
struct Mono {
    double c;
    vector<vector<int>> traces;
    vector<int> idx;
    void read(){
        int n;
        std::cin>>c>>n;
        check(n>0&&n<=4,"monomial");
        for(int k=0;k<n;k++){
            int l;
            std::cin>>l;
            vector<int> w(l);
            for(auto& e:w){
                std::cin>>e;
                if(std::abs(e)!=PIN)idx.push_back(std::abs(e)-1);
            }
            traces.push_back(w);
        }
        require_read();
    }
    // Differentiate each occurrence, with left invariant unit tangent directions.
    double value(const Row& u,int a=-1,int j=-1,int b=-1,int k=-1) const{
        double v=c;
        int r=0;
        for(const auto& w:traces){
            Q z;
            for(auto e:w){
                Q q;
                if(std::abs(e)==PIN) q=E[0];
                else{
                    q=u[std::abs(e)-1];
                    if(r==a && r==b)q=(j==k?-1.:0.)*q; // Normal coordinates.
                    else if(r==a)q=E[j]*q;
                    else if(r==b)q=E[k]*q;
                    r++;
                }
                z=z*(e<0?bar(q):q);
            }
            v*=z.w;
        }
        return v;
    }
};
struct Column {
    vector<Mono> terms;
    double f=0,lap=0;
    V grad,H;
    int n;
    void read(int dim){
        int m;
        std::cin>>m;
        check(m>=1&&m<100000,"number of terms");
        terms.resize(m);
        for(auto& t:terms)t.read();
        n=dim; grad.resize(n); H.resize(n*n);
    }
    void evaluate(const Row& u){
        std::fill(grad.begin(),grad.end(),0.);
        std::fill(H.begin(),H.end(),0.);
        f=0;
        for(const auto& t:terms){
            double val=t.value(u);
            f+=val;
            int d=t.idx.size();
            for(int a=0;a<d;a++)for(int j=0;j<3;j++){
                int i=3*t.idx[a]+j;
                grad[i]+=t.value(u,a,j);
                H[i*n+i]-=val;
                for(int b=0;b<a;b++)for(int k=0;k<3;k++){
                    int l=3*t.idx[b]+k;
                    double v=t.value(u,a,j,b,k);
                    H[i*n+l]+=v;
                    H[l*n+i]+=v;
                }
            }
        }
        lap=0;
        for(int i=0;i<n;i++)lap+=H[i*n+i];
    }
};

class ConditionalChain {
    int ne=0,np=0,M=0,dim=0;
    double dt=0,r=0;
    Rng rng;
    vector<Row> q;
    vector<bool> visible;
    V a;
    vector<vector<Staple>> table;
    Column f[2];
    vector<int> affected;
    V hw[3];
    long long tries=0,accept=0;

    Q field(int t,int i) const {
        Q val=zero;
        for(auto& w:table[i])val=val+w.field(q[t]);
        return val;
    }
    Q endpoint(Q u){
        double b=std::sqrt(dt/2);
        Q v{0,b*rng.normal(),b*rng.normal(),b*rng.normal()};
        double x=norm(v);
        if(x>=pi)return zero;
        v=(x==0?1:std::sin(x)/x)*v;
        v.w=std::cos(x);
        return unit(u*v);
    }
    void node(int t,int i,bool over){
        Q prev=q[t][i],candidate;
        double ratio=0;
        tries++;
        if(t==0||t==2*M){
            Q y=q[t==0?1:2*M-1][i];
            candidate=endpoint(y);
            if(candidate.w==0&&norm(candidate)==0)return;
            auto R=[&](Q z){
                double d=angle(y,z);
                return image_log(d,dt)+d*d/dt-2*log_jac(d);
            };
            ratio=R(candidate)-R(prev);
        }else if(over){
            Q c=q[t-1][i]+q[t+1][i];
            if(norm(c)<1e-10)return;
            c=unit(c);
            candidate=unit((2*dot(prev,c))*c-prev);
        }else{
            Bridge b(q[t-1][i],q[t+1][i],dt,dt);
            if(!b.propose(rng,candidate))return;
            ratio=b.correction(candidate)-b.correction(prev);
        }
        if(r>0)ratio+=r*dt*(t==0||t==2*M?.5:1.)*dot(candidate-prev,field(t,i));
        if(rng.accept(ratio)){q[t][i]=candidate;accept++;}
    }
    void shift(int i,int start){
        // Symmetric rotation of a whole trajectory or its unfixed positive half.
        double width=.43/std::sqrt(1+dt*M/6);
        Q g=unit({1,width*rng.normal(),width*rng.normal(),width*rng.normal()});
        double R=0;
        if(start>0)R=image_log(angle(q[start-1][i],g*q[start][i]),dt)
                    -image_log(angle(q[start-1][i],q[start][i]),dt);
        for(int t=start;t<=2*M;t++){
            Q old=q[t][i];
            if(r>0)R+=r*dt*(t==0||t==2*M?.5:1.)*dot(g*old-old,field(t,i));
        }
        if(rng.accept(R))for(int t=start;t<=2*M;t++)q[t][i]=unit(g*q[t][i]);
    }
    // Conditional expectation of this score is the logarithmic derivative of
    // the corresponding half-strip message, for every chosen decay profile.
    // Mixed derivative of the magnetic action under the two variations.
    // Heat and Jacobian factors have zero mixed part for disjoint X and Y.
    double cross(const V& w,double support)const{
        double z=0;
        for(int k=0;k<=M;k++){
            double weight=std::max(0.,1-k*dt/support);
            if(weight==0)break;
            const Row& u=q[M+k];
            for(int e=0;e<ne;e++)if(a[3*e]){
                Q da=a[3*e]*(E[0]*u[e]);
                for(auto& site:table[e]){
                    for(int i=0;i<int(site.seq.size());i++){
                        int id=std::abs(site.seq[i])-1;
                        if(visible[id])continue;
                        Q dw=Q{0,w[3*id],w[3*id+1],w[3*id+2]}*u[id];
                        Q t;
                        for(int l=0;l<int(site.seq.size());l++){
                            int edge=site.seq[l];
                            t=t*(i==l?(edge<0?bar(dw):dw):directed(u,edge));
                        }
                        z+=weight*weight*r*dt*(k==0||k==M?.5:1.)*site.sign*
                            dot(da,site.forward?bar(t):t);
                    }
                }
            }
        }
        return z;
    }
    V score(int branch,double support)const{
        V v(dim);
        for(int i:affected){
            if(branch<0&&visible[i])continue;
            Q value=zero;
            for(int k=0;k<=M;k++){
                double w=std::max(0.,1-k*dt/support);
                if(w<=0)break;
                int t=M+branch*k;
                Q x=q[t][i];
                if(r>0)value=value+(w*dt*r*((k==0||k==M)?.5:1.))*(field(t,i)*bar(x));
                if(k<M){
                    double z=std::max(0.,1-(k+1)*dt/support);
                    Q y=q[t+branch][i];
                    value=value+((w-z)*heat_slope(angle(x,y),dt))*(y*bar(x));
                }
            }
            v[3*i]=value.x; v[3*i+1]=value.y; v[3*i+2]=value.z;
        }
        return v;
    }
    void prepare(){
        for(auto& p:f)p.evaluate(q[M]);
        check(std::abs(f[0].lap+6*f[0].f)<1.e-8,"first Laplacian");
        for(int k=0;k<3;k++){
            int i=k==2,j=k!=0;
            auto& v=hw[k];
            std::fill(v.begin(),v.end(),0);
            for(int l=0;l<dim;l++)for(int m=0;m<dim;m++){
                const int idx=l*dim+m;
                v[l]+=.5*(f[i].H[idx]*f[j].grad[m]+f[j].H[idx]*f[i].grad[m]);
            }
        }
    }
    V summary(const V& v)const{
        return {sumprod(v,a),sumprod(v,f[0].grad),sumprod(v,f[1].grad),
            sumprod(v,hw[0]),sumprod(v,hw[1]),sumprod(v,hw[2])};
    }

public:
    ConditionalChain(int steps,double h,double strength,uint64_t seed,int warm):
        M(steps),dt(h),r(strength),rng(seed){
        int nx;
        std::cin>>ne>>np>>nx;
        check(std::cin&&ne>0&&ne<=500&&nx>0&&M>1&&M<=512&&dt>0&&dt<=.5,"geometry");
        dim=3*ne; q.assign(2*M+1,Row(ne)); visible.assign(ne,false);a.assign(dim,0.);
        if(warm)for(auto& row:q)for(auto& x:row)x=rng.haar();
        for(int i=0;i<nx;i++){
            int e,s;
            double v;
            std::cin>>e>>s>>v;
            --e;
            visible[e]=true;
            for(int t=0;t<=M;t++)q[t][e]=Q{double(s),0,0,0};
            a[3*e]=s*v;
        }
        check(std::abs(sumprod(a,a)-1)<1.e-12,"unit tangent");
        table.resize(ne);
        for(int p=0;p<np;p++){
            int sign,n;
            std::cin>>sign>>n;
            vector<int> w(n);
            for(int& e:w)std::cin>>e;
            for(int k=0;k<n;k++){
                Staple l{sign,w[k]>0,{}};
                for(int j=1;j<n;j++)l.seq.push_back(w[(k+j)%n]);
                table[std::abs(w[k])-1].push_back(l);
            }
        }
        for(auto& p:f)p.read(dim);
        for(auto& z:hw)z.resize(dim);
        vector<bool> needed(ne,false);
        for(auto& p:f)for(auto& t:p.terms)for(int e:t.idx)needed[e]=true;
        for(int i=0;i<ne;i++)if(needed[i]||a[3*i])affected.push_back(i);
        require_read();
        std::cerr<<"links "<<ne<<" visible "<<nx<<" faces "<<np<<" score-rows "<<affected.size()
                 <<" dt "<<dt<<" T "<<dt*M<<" r "<<r<<" seed "<<seed<<"\n";
    }
    void sweep(bool positive){
        // Average over order and reverse order. Both preserve the target.
        bool rev=rng.uni()<.5;
        bool over=rng.uni()<.25;
        bool rotate=rng.uni()<.18;
        for(int t=0;t<ne;t++){
            int i=rev?t:ne-1-t;
            int start=(positive||visible[i])?M+1:0;
            for(int j=start;j<=2*M;j++)
                node(rev?j:2*M+start-j,i,over);
            if(rotate)shift(i,start);
        }
    }
    V measure(int lag,double support){
        prepare();
        V l=summary(score(-1,support));
        V output;
        for(auto& p:f){output.push_back(p.f);output.push_back(p.lap);}
        for(int k=0;k<3;k++){
            int i=k==2,j=k!=0;
            output.push_back(sumprod(f[i].grad,f[j].grad));
            output.push_back(.5*sumprod(f[i].H,f[j].H));
        }
        output.push_back(l[1]);output.push_back(l[2]);
        // All positive sweeps fix y at time zero and the full negative side.
        // Preserve moments for conditional lags 0,1,2,4,...,lag/2.
        vector<V> sequence;
        for(int j=0;j<=lag;j++){
            if(j)sweep(true);
            V x=summary(score(1,support));
            for(int l=0;l<2;l++)x.push_back(cross(f[l].grad,support));
            sequence.push_back(x);
        }
        for(int j=0;j<8;j++){
            double sum=0;
            for(const auto& x:sequence)sum+=x[j];
            output.push_back(sum/(lag+1));
        }
        for(int d=0;d<=lag/2;d=(d?2*d:1)){
            for(int i=0;i<3;i++)for(int j=std::max(1,i);j<3;j++){
                double s=0;
                for(int t=0;t+d<=lag;t++)
                    s+=sequence[t][i]*sequence[t+d][j]+sequence[t][j]*sequence[t+d][i];
                output.push_back(s/(2*(lag+1-d)));
            }
        }
        return output;
    }
    void report(int n)const{
        std::cerr<<"outer "<<n<<" node acceptance "<<double(accept)/tries<<"\n";
    }
    void validation();
};

int main(int argc,char** argv){
    try{
        check(argc==11,"steps dt r seed warm burn samples between lag score-support");
        ConditionalChain chain(std::stoi(argv[1]),std::stod(argv[2]),std::stod(argv[3]),
                               std::stoull(argv[4]),std::stoi(argv[5]));
        int burn=std::stoi(argv[6]),samples=std::stoi(argv[7]);
        int between=std::stoi(argv[8]),lag=std::stoi(argv[9]);
        double support=std::stod(argv[10]);
        check(lag>=2 && (lag&(lag-1))==0 && support>0 && between>0,"inner length");
        if(samples<0){chain.validation();return 0;}
        for(int i=0;i<burn;i++)chain.sweep(false);
        std::cout<<std::setprecision(11);
        for(int i=1;i<=samples;i++){
            for(int k=0;k<between;k++)chain.sweep(false);
            V row=chain.measure(lag,support);
            std::cout<<i; for(double v:row)std::cout<<","<<v;
            std::cout<<"\n";
            if(i%500==0||i==samples){chain.report(i);std::cout.flush();}
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}

void ConditionalChain::validation(){
    // Central finite differences of the two-column jets and of the
    // change-of-variables score with every other link held fixed.
    prepare();
    auto change=[](Q x,double s,int j){
        return unit((Q{std::cos(s),0,0,0}+std::sin(s)*E[j])*x);
    };
    double eps=2.e-5,grad=0,diag=0,off=0,ds=0,heat=0;
    auto value=[&](Column& p){
        double a=0;for(auto& t:p.terms)a+=t.value(q[M]);
        return a;
    };
    for(auto& p:f){
        for(int e:affected)for(int j=0;j<3;j++){
            Q z=q[M][e];
            q[M][e]=change(z,eps,j);double v=value(p);
            q[M][e]=change(z,-eps,j);double u=value(p);q[M][e]=z;
            int t=e*3+j;
            grad=std::max(grad,std::abs((v-u)/(2*eps)-p.grad[t]));
            diag=std::max(diag,std::abs((v+u-2*p.f)/(eps*eps)-p.H[dim*t+t]));
        }
        for(auto& t:p.terms)if(t.idx.size()>=2){
            int e=t.idx[0],w=t.idx[1];if(e==w)continue;
            Q x=q[M][e],y=q[M][w];int j=rng.index(3),k=rng.index(3);
            double a=0;
            for(int u:{1,-1})for(int v:{1,-1}){
                q[M][e]=change(x,u*eps,j);q[M][w]=change(y,v*eps,k);
                a+=u*v*value(p);
            }
            q[M][e]=x;q[M][w]=y;
            off=std::max(off,std::abs(a/(4*eps*eps)-p.H[dim*(3*e+j)+3*w+k]));
        }
    }
    eps=1.e-6;
    for(double h:{.125,.25,.5})for(double t:{.01,.1,.8,1.2,2.8,3.,3.1,3.14}){
        double d=(image_log(t-eps,h)-image_log(t+eps,h))/(2*eps*std::sin(t));
        heat=std::max(heat,std::abs(d-heat_slope(t,h))/(1+std::abs(d)));
    }
    for(double support:{.5,1.25,10.})for(int b:{-1,1}){
        V g=score(b,support);
        for(int e:affected)if(!visible[e]||b>0)for(int j=0;j<3;j++){
            double r0=0;
            for(int sign:{-1,1}){
                Q last;
                for(int k=0;k<=M;k++){
                    int t=M+b*k;
                    Q x=change(q[t][e],sign*eps*std::max(0.,1-k*dt/support),j);
                    if(k)r0+=sign*image_log(angle(x,last),dt);
                    r0+=sign*dt*r*(k==0||k==M?.5:1.)*dot(x,field(t,e));last=x;
                }
            }
            ds=std::max(ds,std::abs(r0/(2*eps)-g[3*e+j]));
        }
    }
    // Cross-check the X-Y Hessian on simultaneous rotations. Rebuild
    // each signed face once from the smallest indexed edge and sum traces.
    double mixed_action=0;
    eps=3.e-4;
    for(double support:{.5,1.25,10.})for(const auto& col:f){
        const V& v=col.grad;
        double diff=0;
        for(int k=0;k<=M;k++){
            double g=std::max(0.,1-k*dt/support);
            if(g==0.)continue;
            double weight=r*dt*(k==0||k==M?.5:1.);
            for(int e=0;e<ne;e++)for(const auto& st:table[e]){
                vector<int> face=st.seq;
                if(std::any_of(face.begin(),face.end(),[e](int x){return std::abs(x)<=e+1;}))continue;
                face.push_back((st.forward?1:-1)*(e+1));
                for(int u:{-1,1})for(int w:{-1,1}){
                    Q z;
                    for(int edge:face){
                        int idx=std::abs(edge)-1;
                        Q x=q[M+k][idx];
                        Q t{0,u*a[3*idx]+w*v[3*idx],w*v[3*idx+1],w*v[3*idx+2]};
                        double m=norm(t);
                        if(m>0){
                            double y=g*eps*m;
                            x=(Q{std::cos(y),0,0,0}+(std::sin(y)/m)*t)*x;
                        }
                        z=z*(edge<0?bar(x):x);
                    }
                    diff+=u*w*st.sign*weight*z.w;
                }
            }
        }
        mixed_action=std::max(mixed_action,std::abs(diff/(4*eps*eps)-cross(v,support)));
    }
    std::cout<<"mixed action "<<mixed_action<<"\n";
    check(mixed_action<1.e-6,"mixed action derivative");
    std::cout<<"central differences: gradient "<<grad<<" diagonal "<<diag
             <<" mixed "<<off<<" score "<<ds<<" heat relative "<<heat<<"\n";
    check(grad<1.e-6&&diag<1.e-4&&off<1.e-4&&ds<1.e-5&&heat<2.e-6,"derivatives");
}
