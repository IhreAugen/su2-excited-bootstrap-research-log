// Paired conditional updates given all transverse paths and insertion marks.
// Grid points are observables and interpolation anchors, not an action mesh.
#define SU2_PATH_SAMPLER_ONLY
#include "../paths/path_mc.cpp"
#include "particles.hpp"

struct Saved { Node* node; Q value; };
class ConditionalCopies {
    Sampler& s;
    int L,n,lo,width,depth,picked;
    bool green;
    vector<array<int,2>> next_to;
    vector<int> ids;
    vector<Saved> initial;
    vector<int> radii;

    vector<Q> sample(){
        vector<Q> result;
        result.reserve(width*ids.size());
        for(int i:ids) for(int k=lo;k<lo+width;++k)result.push_back(s.link_value(i,k));
        return result;
    }
    void remember(){
        initial.clear();
        for(int i:ids)for(auto& p:s.paths[i])initial.push_back({&p.second,p.second.q});
    }
    void restore(){
        for(auto& a:initial)a.node->q=a.value;
    }
    void update(Rng& inside){
        // Use a separate innovation stream. The outer chain never uses these draws.
        std::swap(inside,s.rng);
        for(int i:ids){
            s.update_nodes(s.paths[i]);
            s.rotate_path(s.paths[i]);
        }
        std::swap(inside,s.rng);
    }
    vector<Q> interior(const NormalPaths& work,Rng& r)const{
        vector<Q> out;
        BridgeCounts count;
        for(const auto& path:work.x)for(int k=lo;k<lo+width-1;++k){
            double time=(k+.5)*s.dt;
            auto hi=path.upper_bound(time),left=std::prev(hi);
            check(left->first<time,"observation at an insertion");
            out.push_back(radial_bridge(left->second.q,hi->second.q,
                               time-left->first,hi->first-time,r,count));
        }
        return out;
    }
    void odd_kernel(const vector<Q>& a,const vector<Q>& b){
        // Avoiding the diagonal: a single-point IVP needs no empirical bound.
        // Order of channels: linear, inverse Laplacian k<=5, full inverse.
        double out[7]={};
        int steps=width-1;
        vector<array<double,3>> each(n);
        for(int j=0;j<picked;++j)for(int k=0;k<steps;++k){
            double sum[3]={},diag[3]={},near[3]={};
            for(int i=0;i<n;++i){
                int id=(n*j+i)*steps+k;
                double c=dot(a[id],b[id]);
                double sine=norm(a[id]-b[id])*norm(a[id]+b[id])*.5;
                check(sine>0,"coincident bridge copies");
                double d=2*c,d2=d*d;
                double g=2.*d/3+4.*d*(d2-2)/15+6.*d*(d2*d2-4*d2+3)/35;
                each[i]={c,g,pi*.25*c/sine};
                for(int l=0;l<3;l++){
                    sum[l]+=each[i][l];
                    diag[l]+=each[i][l]*each[i][l];
                }
            }
            for(int i=0;i<n;++i)for(int z:next_to[i])for(int l=0;l<3;++l)
                near[l]+=2*each[i][l]*each[z][l];
            out[0]+=diag[0];
            for(int l=0;l<3;++l){
                out[1+2*l]+=near[l];
                out[2+2*l]+=sum[l]*sum[l]-diag[l]-near[l];
            }
        }
        for(double val:out)std::cout<<","<<val/(steps*picked*n);
    }
    void observe(int row,int h,const vector<Q>& a,const vector<Q>& b,
                 const vector<Q>& u={},const vector<Q>& v={}){
        // ga = lagged overlap, self = on-site part, shells for equal times.
        vector<double> shell(L/2+1,0),o(n*width),sum(width);
        array<double,5> ga{},self{};
        array<int,5> lags{{0,1,2,4,8}};
        int nlags=0;
        while(nlags<5 && lags[nlags]*s.dt<=2)++nlags;
        double raw=0;
        for(int j=0;j<picked;++j){
            std::fill(sum.begin(),sum.end(),0.);
            for(int x=0;x<n;++x)for(int t=0;t<width;++t){
                int k=(j*n+x)*width+t;
                double v=dot(a[k],b[k]);
                o[x*width+t]=v;
                sum[t]+=v;
            }
            for(int x=0;x<n;++x)for(int y=0;y<=x;++y){
                double part=0;
                for(int t=0;t<width;++t)part+=o[x*width+t]*o[y*width+t];
                shell[radii[x*n+y]]+=part*(1+(x!=y));
            }
            for(int t=0;t<width;t++){
                raw+=sum[t];
                for(int k=0;k<nlags && t+lags[k]<width;++k){
                    ga[k]+=sum[t]*sum[t+lags[k]];
                    for(int x=0;x<n;++x)self[k]+=o[x*width+t]*o[x*width+t+lags[k]];
                }
            }
        }
        double total=0;
        for(double v:shell)total+=v;
        check(std::abs(total-ga[0])<1e-8*n*picked*width,"shells do not reconstruct");
        check(std::abs(shell[0]-self[0])<1e-8*n*picked*width,"on-site mismatch");
        double vol=n*picked*width;
        std::cout<<row<<","<<h<<","<<raw/vol;
        for(int k=0;k<nlags;++k){
            double norm=n*picked*(width-lags[k]);
            std::cout<<","<<ga[k]/norm<<","<<self[k]/norm;
        }
        for(int k=1;k<=L/2;++k)std::cout<<","<<shell[k]/vol;
        if(green){
            if(h)odd_kernel(u,v);
            else std::cout<<",nan,nan,nan,nan,nan,nan,nan";
        }
        std::cout<<"\n";
    }

public:
    ConditionalCopies(Sampler& src,int size,int max_depth,int nlayers,bool extra):
            s(src),L(size),n(L*L),lo(s.grid/4),width(2*lo+1),
            depth(max_depth),picked(nlayers),green(extra),radii(n*n){
        check(L>=3 && s.ne==3*n*L && s.np==s.ne && s.ends==1,"torus required");
        check((s.dt==0.5||s.dt==0.25) && s.T>=8,"time window");
        check(picked>=1 && picked<=L && depth>=1 && depth<=1024 && !(depth&(depth-1)),"copy options");
        for(int i=0;i<n;++i)next_to.push_back({(i+L)%n,i-i%L+(i+1)%L});
        for(int x=0;x<n;++x)for(int y=0;y<n;++y){
            int u=std::abs(x/L-y/L),v=std::abs(x%L-y%L);
            radii[x*n+y]=std::max(std::min(u,L-u),std::min(v,L-v));
        }
        for(int p=0;p<s.np;++p){
            int j=-1,count=0;
            check(s.faces[p].size==4 && s.faces[p].sign==1,"faces");
            for(int k=0;k<4;++k){
                int i=s.idx(p,k);
                if(i%3==0){
                    ++count;
                    if(j<0)j=i/(3*n);
                    check(j==i/(3*n),"normal layer index");
                }
            }
            check(count==0 || count==2,"two normal sides");
        }
    }
    void header(){
        std::cout<<"row,h,overlap";
        for(int k:{0,1,2,4,8})if(k*s.dt<=2)
            std::cout<<",chi"<<int(k*s.dt*100)<<",self"<<int(k*s.dt*100);
        for(int k=1;k<=L/2;++k)std::cout<<",shell"<<k;
        if(green)std::cout<<",midSelf,midNear,midFar,fiveNear,fiveFar,oddNear,oddFar";
        std::cout<<"\n";
    }
    void cloud_run(int row,Rng& first,Rng& second,Rng& shared,int particles,bool redraw,
                   Rng& mid_a,Rng& mid_b){
        vector<int> which(s.ne,-1);
        for(int z=0;z<int(ids.size());++z)which[ids[z]]=z;
        Environment env(shared);
        NormalPaths initial_paths(int(ids.size()),s.grid,s.dt,s.r);
        for(int i:ids)for(int k=0;k<=s.grid;++k)
            initial_paths.x[which[i]].emplace(k*s.dt,Knot{s.link_value(i,k)});
        vector<int> face_id(s.np,-1);
        for(int p=0;p<s.np;++p)for(int k=0;k<4;++k){
            int i=which[s.idx(p,k)];
            if(i<0 || s.faces[p].wires[k]<0)continue;
            int j=which[s.idx(p,(k+2)%4)];
            check(j>=0 && s.faces[p].wires[(k+2)%4]<0,"opposite pair");
            int a=s.faces[p].wires[(k+1)%4],b=s.faces[p].wires[(k+3)%4];
            face_id[p]=int(env.active.size());
            env.active.push_back({i,j,a,b});
            for(int e:{std::abs(a)-1,std::abs(b)-1})if(!env.fixed.count(e)){
                auto& path=env.fixed[e];
                for(auto& kv:s.paths[e])path.emplace(kv.first,Knot{kv.second.q});
            }
        }
        check(env.active.size()==2*ids.size(),"active face count");
        for(const auto& ptr:s.events)if(face_id[ptr->p]>=0){
            double t=ptr->t;
            Mark m=env.get(env.active[face_id[ptr->p]],t);
            Q u=s.paths[ids[m.i]].at(t).q,v=s.paths[ids[m.j]].at(t).q;
            double w=s.weight(ptr->p,ptr->nodes);
            check(std::abs(dot(u,m.field(m.i,v))-w)<1e-12 &&
                  std::abs(dot(v,m.field(m.j,u))-w)<1e-12,"field convention");
            initial_paths.add(m,t,u,v);
        }
        check(env.counts.requests==0,"initial insertion missing from environment");
        vector<vector<Q>> measurements{initial_paths.sample()};
        observe(row,0,measurements.front(),measurements.front());
        Cloud cloud(particles);
        vector<vector<Q>> middle(1);
        long long requests=0,draws=0,marks=0;
        for(int arm=0;arm<2;++arm){
            NormalPaths work=initial_paths;
            Rng& rng=arm?second:first;
            int k=1;
            for(int h=1;h<=depth;++h){
                if(redraw)work.poisson(env,rng);
                work.sweep(rng,cloud);
                marks+=work.marks.size();
                if(!(h&(h-1))){
                    vector<Q> z=green?interior(work,arm?mid_b:mid_a):vector<Q>{};
                    if(arm){
                        observe(row,h,measurements[k],work.sample(),middle[k],z);
                        ++k;
                    }else{
                        measurements.push_back(work.sample());
                        middle.push_back(std::move(z));
                    }
                }
            }
            requests+=work.counts.requests;
            draws+=work.counts.draws;
        }
        std::cerr<<"inner "<<row<<" "<<env.counts.requests<<" "<<env.counts.draws
                 <<" "<<requests<<" "<<draws<<" "<<marks/(2.*depth*s.T*env.active.size())<<"\n";
    }
    void run(int row,Rng& first,Rng& second,Rng& shared,int particles,bool redraw,
             Rng& mid_a,Rng& mid_b){
        ids.clear();
        for(int l=0;l<picked;++l){
            int layer=(row-1+l*L/picked)%L;
            for(int x=0;x<n;++x)ids.push_back(3*(layer*n+x));
        }
        if(particles)return cloud_run(row,first,second,shared,particles,redraw,mid_a,mid_b);
        remember();
        auto refresh=s.refresh,rotate=s.rotate;
        vector<vector<Q>> measurements{sample()};
        observe(row,0,measurements.front(),measurements.front());
        for(int h=1;h<=depth;h++){
            update(first);
            if(!(h&(h-1)))measurements.push_back(sample());
        }
        restore();
        int k=1;
        for(int h=1;h<=depth;h++){
            update(second);
            if(!(h&(h-1)))observe(row,h,measurements[k++],sample());
        }
        restore();
        s.refresh=refresh;
        s.rotate=rotate;
        auto start=sample();
        for(size_t i=0;i<start.size();++i)
            check(norm(start[i]-measurements[0][i])==0,"restored anchors");
    }
    void outer(int row)const{
        double bulk=0,whole=0,lag=0;
        for(int p=0;p<s.np;++p)for(int k=0;k<s.grid;++k){
            double w=s.at_grid(p,k);
            whole+=w;
            if(lo<=k && k<lo+width)bulk+=w;
        }
        int d=int(1/s.dt);
        for(int i=0;i<s.ne;++i)for(int k=lo;k<lo+width-d;++k)
            lag+=dot(s.link_value(i,k),s.link_value(i,k+d));
        std::cerr<<"outer "<<row<<" "<<s.events.size()/(s.T*s.np)<<" "<<whole/(s.grid*s.np)
                 <<" "<<bulk/(width*s.np)<<" "<<lag/(s.ne*(width-d))<<"\n";
    }
};
int main(int argc,char** argv){
    try{
        check(argc==12 || argc==14,"L seed r grid dt burn samples hot stride depth picked [particles redraw]");
        int L=std::stoi(argv[1]),burn=std::stoi(argv[6]),n=std::stoi(argv[7]);
        int stride=std::stoi(argv[9]),depth=std::stoi(argv[10]),picked=std::stoi(argv[11]);
        auto seed=std::stoull(argv[2]);
        check(burn>=0 && stride>0 && n>0,"sampling controls");
        std::cout<<std::setprecision(13);
        std::cerr<<std::setprecision(13);
        Sampler base(seed,std::stod(argv[3]),std::stoi(argv[4]),std::stod(argv[5]),std::stoi(argv[8])!=0,1,false);
        Rng first(seed+1000000),second(seed+2000000),shared(seed+3000000);
        int particles=argc==14?std::stoi(argv[12]):0;
        bool redraw=argc==14 && std::stoi(argv[13])==1;
        check(argc==12 || (particles>=2 && (std::string(argv[13])=="0" || redraw)),"particle options");
        Rng mid_a(seed+4000000),mid_b(seed+5000000);
        ConditionalCopies cc(base,L,depth,picked,particles>0);
        cc.header();
        for(int i=0;i<burn;++i)base.sweep();
        base.report(burn);
        for(int row=1;row<=n;++row){
            for(int i=0;i<stride;++i)base.sweep();
            cc.outer(row);
            cc.run(row,first,second,shared,particles,redraw,mid_a,mid_b);
            if(row%100==0 || row==n){
                base.report(burn+row*stride);
                std::cout.flush();
            }
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
