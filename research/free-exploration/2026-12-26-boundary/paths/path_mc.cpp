// Magnetic insertions at continuous times on a product of SU(2) Brownian loops.
// C++17. No midpoint or Trotter factorization of the magnetic action.
#include "brownian.hpp"

struct Face { int sign=1, size=0; array<int,4> wires{}; };
struct Event;
struct Node { Q q; Event* event=nullptr; };
using Path=std::map<double,Node>;
struct Event { int p; double t; array<Node*,4> nodes{}; };
struct Label { int index, layer, channel; };
struct Rate {
    long long tried=0, accepted=0;
    double ratio() const {return tried?double(accepted)/tried:0;}
};

#include "corner_observer.hpp"
#include "slice_observer.hpp"

class Sampler {
    // Optional conditional path experiments. Ordinary sweep and CLI unchanged.
    friend class ConditionalCopies;
    friend class ContactObserver;
    Rng rng;
    int grid, ne, np;
    double dt,T,r;
    vector<Face> faces;
    vector<Label> spatial, temporal;
    vector<Path> paths;
    vector<vector<Node*>> anchor;
    vector<std::unique_ptr<Event>> events;
    Rate birth, death, refresh, rotate;
    int ends; // 0 circle, 1 Haar/free, 2 identity/free, 3 pinned plane
    CornerObserver corners;
    SliceObserver slice;
    int idx(int p,int k) const {return std::abs(faces[p].wires[k])-1;}
    double weight(int p,const array<Node*,4>& nodes) const {
        Q w;
        const auto& face=faces[p];
        for(int k=0;k<face.size;k++){
            auto q=nodes[k]->q;
            w=w*(face.wires[k]>0?q:bar(q));
        }
        return face.sign*w.w;
    }
    double at_grid(int p, int k) const {
        array<Node*,4> nodes{};
        for(int j=0;j<faces[p].size;j++) nodes[j]=anchor[idx(p,j)][k];
        return weight(p,nodes);
    }
    double log_event(const Event& e) const {
        double value=1+weight(e.p,e.nodes);
        check(value>0,"zero insertion factor");
        return std::log(value);
    }
    Bridge bridge(const Path& path, double t, Path::const_iterator right) const {
        auto left=(right==path.begin()?std::prev(path.end()):std::prev(right));
        double a=t-left->first;
        if(!(a>0)) a+=T;
        if(right!=path.end() && right->first==t) ++right;
        if(right==path.end()) right=path.begin();
        double b=right->first-t;
        if(!(b>0)) b+=T;
        return Bridge(left->second.q,right->second.q,a,b);
    }
    void add_event(){
        birth.tried++;
        int p=rng.index(np);
        double t=T*rng.uni();
        if(ends==3){
            if(t==slice.mid)return;
            if(t<slice.mid)p+=np;
            if(faces[p].size==0)return; // known factors on the negative arm
        }
        const int count=faces[p].size;
        array<Node,4> proposal;
        array<Node*,4> pointers{};
        double ratio=std::log(r*T*np/(events.size()+1));
        for(int j=0;j<count;j++){
            auto& path=paths[idx(p,j)];
            auto right=path.lower_bound(t);
            if(right!=path.end() && right->first==t) return;
            Bridge b=bridge(path,t,right);
            if(!b.propose(rng,proposal[j].q))return;
            ratio+=b.correction(proposal[j].q);
            pointers[j]=&proposal[j];
        }
        double value=1+weight(p,pointers);
        if(value<=0 || !rng.accept(ratio+std::log(value)))return;
        auto e=std::make_unique<Event>();
        e->p=p; e->t=t;
        for(int j=0;j<count;j++){
            proposal[j].event=e.get();
            auto result=paths[idx(p,j)].emplace(t,proposal[j]);
            check(result.second,"time collision");
            e->nodes[j]=&result.first->second;
        }
        events.push_back(std::move(e));
        birth.accepted++;
    }
    void drop_event(){
        death.tried++;
        if(events.empty())return;
        int id=rng.index(int(events.size()));
        const Event& e=*events[id];
        double ratio=std::log(events.size()/(r*T*np))-log_event(e);
        for(int j=0;j<faces[e.p].size;j++){
            auto& path=paths[idx(e.p,j)];
            auto it=path.find(e.t);
            check(it!=path.end() && it->second.event==&e,"broken event");
            ratio-=bridge(path,e.t,it).correction(it->second.q);
        }
        if(!rng.accept(ratio))return;
        for(int j=0;j<faces[e.p].size;j++)paths[idx(e.p,j)].erase(e.t);
        if(id!=int(events.size())-1) events[id]=std::move(events.back());
        events.pop_back();
        death.accepted++;
    }
    void update_end(Node& n,Q neighbor,double t){
        // For a free endpoint the one adjacent heat kernel is the conditional law.
        // The unconditional tangent Gaussian gives a symmetric MH support.
        refresh.tried++;
        double f=std::sqrt(t/2);
        Q inc{0,f*rng.normal(),f*rng.normal(),f*rng.normal()};
        double u=norm(inc);
        if(u>=pi)return;
        Q q=(u==0?1:std::sin(u)/u)*inc; q.w=std::cos(u);
        Q candidate=unit(neighbor*q);
        auto correction=[t](double d){return image_log(d,t)+d*d/t-2*log_jac(d);};
        if(rng.accept(correction(angle(neighbor,candidate))-correction(angle(neighbor,n.q)))){
            n.q=candidate;
            refresh.accepted++;
        }
    }
    void update_nodes(Path& path){
        for(auto it=path.begin();it!=path.end();++it){
            Node& n=it->second;
            if(ends && it==path.begin()){
                auto right=std::next(it);
                if(ends==1||(ends==3&&it->first==0))update_end(n,right->second.q,right->first);
                continue;
            }
            if(ends && std::next(it)==path.end()){
                auto left=std::prev(it);
                update_end(n,left->second.q,T-left->first);
                continue;
            }
            Q old=n.q, candidate;
            refresh.tried++;
            Bridge b=bridge(path,it->first,it);
            if(!b.propose(rng,candidate))continue;
            double ratio=b.correction(candidate)-b.correction(old);
            if(n.event)ratio-=log_event(*n.event);
            n.q=candidate;
            if(n.event)ratio+=log_event(*n.event);
            if(!rng.accept(ratio))n.q=old;
            else refresh.accepted++;
        }
    }
    void rotate_path(Path& path){
        rotate.tried++;
        double width=0.6/std::sqrt(1+T/6);
        Q left=unit({1,width*rng.normal(),width*rng.normal(),width*rng.normal()});
        double ratio=0;
        if(ends==2||(ends==3&&path.begin()->first==slice.mid)){
            auto it=std::next(path.begin());
            Q q=it->second.q;
            ratio+=image_log(angle(path.begin()->second.q,left*q),it->first-path.begin()->first)
                  -image_log(angle(path.begin()->second.q,q),it->first-path.begin()->first);
        }
        for(auto& x:path){
            if((ends==2 && x.first==0)||(ends==3 && x.first==slice.mid && path.begin()->first==slice.mid))continue;
            Node& n=x.second;
            if(n.event)ratio-=log_event(*n.event);
            n.q=unit(left*n.q);
            if(n.event)ratio+=log_event(*n.event);
        }
        if(!rng.accept(ratio)){
            for(auto& x:path)if((ends!=2 || x.first!=0)&&!(ends==3 && x.first==slice.mid && path.begin()->first==slice.mid))x.second.q=unit(bar(left)*x.second.q);
        }else rotate.accepted++;
    }
public:
    Sampler(uint64_t seed,double coupling,int steps,double step,bool warm,int mode,
            bool observe_corners=true):
            rng(seed),grid(steps),dt(step),T(grid*dt),r(coupling),ends(mode<0?0:mode){
        int n_space,n_time;
        check(grid>=8 && grid%8==0 && dt>0 && dt<=0.5 && r>=0,"parameters");
        std::cin>>ne>>np>>n_space>>n_time;
        check(std::cin && ne>0 && np>0,"missing geometry");
        faces.resize(np);
        for(auto& face:faces){
            std::cin>>face.sign>>face.size;
            check((face.sign==1 || face.sign==-1) && face.size>=2 && face.size<=4,"face");
            for(int j=0;j<face.size;j++){
                std::cin>>face.wires[j];
                int edge=std::abs(face.wires[j]);
                check(edge>=1 && edge<=ne,"link index");
                for(int k=0;k<j;k++) check(std::abs(face.wires[k])!=edge,"repeated edge");
            }
        }
        if(ends==3){
            slice.initialize(ne,grid,T,n_space,n_time,faces);
            n_space=n_time=0;
        }
        spatial.resize(n_space);
        temporal.resize(n_time);
        for(auto& l:spatial) std::cin>>l.index>>l.layer>>l.channel;
        for(auto& l:temporal){std::cin>>l.index>>l.layer>>l.channel; --l.index;}
        check(bool(std::cin),"truncated shape");
        check(mode>=-1 && mode<=3,"end mode");
        if(observe_corners&&mode>=0&&mode!=3)corners.initialize(grid,dt,!ends);
        paths.resize(ne); anchor.resize(ne);
        for(int i=0;i<ne;i++){
            bool pinned=ends==3&&slice.sign[i];
            for(int k=pinned?grid/2:0;k<grid+int(ends!=0);k++){
                Node& n=paths[i][k*dt];
                if(pinned&&k==grid/2)n.q=double(slice.sign[i])*Q{};
                else if(warm && (ends!=2 || k!=0))n.q=rng.haar();
                anchor[i].push_back(&n);
            }
        }
        std::cerr<<"links "<<ne<<" faces "<<np<<" T "<<T<<" dt "<<dt<<" r "<<r<<" seed "<<seed<<" Haar "<<warm<<"\n";
    }
    void sweep(){
        // Fixed number independent of the present insertion count.
        int moves=int(std::ceil(2*r*T*np));
        for(int i=0;i<moves;i++){
            if(rng.uni()<0.5)add_event(); else drop_event();
        }
        for(auto& path:paths){
            update_nodes(path);
            rotate_path(path);
        }
    }
    void header(){
        if(ends==3)return;
        if(!corners.pairs.empty())return corners.header();
        std::cout<<"sweep,NoverTP,mag";
        if(ne==2)std::cout<<",same,xx,yy,xy,lag";
        else for(int a=0;a<3;a++)for(auto key:{"P2","P3","P4","tip1","tip2","tip4","bulk1","bulk2","bulk4"})
            std::cout<<","<<key<<"_"<<a;
        std::cout<<"\n";
    }
    void measure(int it){
        if(ends==3)return slice.measure(paths,faces,events,it);
        if(!corners.pairs.empty())return corners.measure(anchor,it,events.size()/(T*np));
        double mag=0;
        for(int p=0;p<np;p++)for(int k=0;k<grid;k++)mag+=at_grid(p,k);
        std::cout<<it<<","<<events.size()/(T*np)<<","<<mag/(grid*np);
        if(ne==2){
            Q x{0,0,0,0},y{0,0,0,0};
            double same=0,lag=0;
            for(int k=0;k<grid;k++){
                auto a=anchor[0][k]->q,b=anchor[1][k]->q;
                x=x+a; y=y+b; same+=dot(a,b);
                lag+=dot(a,anchor[0][(k+1)%grid]->q);
            }
            std::cout<<","<<same/grid<<","<<dot(x,x)/grid<<","<<dot(y,y)/grid<<","<<dot(x,y)/grid<<","<<lag/grid;
        }else{
            double v[3][9]={};
            int counts[3][9]={};
            for(auto l:spatial){
                for(int k=0;k<grid;k++)v[l.layer][l.channel]+=at_grid(l.index,k);
                counts[l.layer][l.channel]+=grid;
            }
            for(auto l:temporal){
                for(int m=0;m<3;m++){
                    int c=3+3*l.channel+m;
                    for(int k=0;k<grid;k++)v[l.layer][c]+=dot(anchor[l.index][k]->q,anchor[l.index][(k+(1<<m))%grid]->q);
                    counts[l.layer][c]+=grid;
                }
            }
            for(int a=0;a<3;a++)for(int c=0;c<9;c++){
                check(counts[a][c]>0,"empty channel");
                std::cout<<","<<v[a][c]/counts[a][c];
            }
        }
        std::cout<<"\n";
    }
    // Read-only snapshots for independent measurements on periodic grids.
    // No sampler state, transition probabilities or random draws are changed.
    int time_points() const {return grid;}
    Q link_value(int i,int k)const {return anchor[i][k]->q;}
    int face_count() const {return np;}
    double face_value(int p,int k)const {return at_grid(p,k);}
    vector<int> insertion_counts()const {
        vector<int> c(np);
        for(const auto& e:events)++c[e->p%np];
        return c;
    }
    void report(int n)const{
        std::cerr<<"sweep "<<n<<" events "<<events.size()<<" accepted birth "<<birth.ratio()
                 <<" death "<<death.ratio()<<" refresh "<<refresh.ratio()<<" rotation "<<rotate.ratio()<<"\n";
    }
};

#ifndef SU2_PATH_SAMPLER_ONLY
int main(int argc, char** argv){
    try{
        if(argc==2 && std::string(argv[1])=="heat"){
            double t,x;
            while(std::cin>>t>>x)std::cout<<std::setprecision(17)<<image_log(x,t)+t/4+std::log(2*std::sqrt(pi))-1.5*std::log(t)<<"\n";
            return 0;
        }
        check(argc==8 || argc==9,"arguments: seed r grid dt burn samples HaarStart [cornerEnds]");
        Sampler run(std::stoull(argv[1]),std::stod(argv[2]),std::stoi(argv[3]),std::stod(argv[4]),std::stoi(argv[7])!=0,argc==8?-1:std::stoi(argv[8]));
        int burn=std::stoi(argv[5]), n=std::stoi(argv[6]);
        std::cout<<std::setprecision(10);
        run.header();
        for(int j=1;j<=burn+n;j++){
            run.sweep();
            if(j>burn)run.measure(j-burn);
            if(j%1000==0 || j==burn+n){run.report(j);std::cout.flush();}
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
#endif
