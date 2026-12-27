// Read-only mark graph on the open continuous-time path sampler.
#define SU2_PATH_SAMPLER_ONLY
#include "../paths/path_mc.cpp"
#include "../replica/particles.hpp"
#include "deletion.hpp"

struct Meeting { int i,j; double t,W; Q x,y; };
struct Bond { int i,j; double weight,draw; bool space; };
struct Reading { int index; double t; Q x; };

class ContactObserver {
    Sampler& s;
    int L,n;
    Rng knots,marks,draw;
    BridgeCounts count;
    int normal(int e,int layer)const{
        return e%3==0 && (e/3)/n==layer ? (e/3)%n : -1;
    }

    vector<Meeting> base(int layer,vector<int>& faces)const{
        vector<Meeting> out;
        vector<int> pos(s.np,-1);
        for(int p=0;p<s.np;++p){
            for(int k=0;k<4;++k){
                if(s.faces[p].wires[k]<0 || normal(s.idx(p,k),layer)<0)continue;
                check(normal(s.idx(p,(k+2)%4),layer)>=0,"face opposite");
                pos[p]=k;
                faces.push_back(p);
            }
        }
        check(faces.size()==2u*n,"sheet size");
        for(auto& ptr:s.events){
            int k=pos[ptr->p];
            if(k<0)continue;
            int j=(k+2)%4;
            out.push_back({normal(s.idx(ptr->p,k),layer),normal(s.idx(ptr->p,j),layer),
                            ptr->t,s.weight(ptr->p,ptr->nodes),ptr->nodes[k]->q,ptr->nodes[j]->q});
        }
        return out;
    }

    // Add an independent homogeneous unit-rate process. The existing marks
    // have intensity 1+W conditional on the path, so the sum has intensity 2+W.
    void augment(int layer,const vector<int>& faces,vector<Meeting>& hits){
        std::map<int,Knots> lazy;
        auto at=[&](int i,double t){
            auto& path=lazy[i];
            if(path.empty()){
                for(const auto& x:s.paths[i])path.emplace(x.first,Knot{x.second.q});
            }
            return query(path,t,knots,count);
        };
        for(int p:faces){
            for(double t=-std::log(marks.uni());t<s.T;t-=std::log(marks.uni())){
                Meeting m{-1,-1,t,0,Q{},Q{}};
                Q product;
                for(int k=0;k<4;k++){
                    int edge=s.idx(p,k);
                    int place=normal(edge,layer);
                    Q x=at(edge,t);
                    if(s.faces[p].wires[k]>0){
                        if(place>=0){m.i=place; m.x=x;}
                        product=product*x;
                    }else{
                        if(place>=0){m.j=place; m.y=x;}
                        product=product*bar(x);
                    }
                }
                check(m.i>=0 && m.j>=0 && s.faces[p].sign==1,"extra insertion");
                m.W=product.w;
                hits.push_back(m);
            }
        }
    }

    void record(int row,int layer,int rate,int span,const vector<Meeting>& hits){
        int left=s.grid/2-span,right=s.grid/2+span;
        double low=left*s.dt,high=right*s.dt;
        int nodes=n;
        vector<Bond> bonds;
        vector<vector<Reading>> lines(n);
        for(int i=0;i<n;++i)lines[i].push_back({i,s.T/2,s.link_value(3*(layer*n+i),s.grid/2)});
        for(const auto& m:hits)if(m.t>low && m.t<high){
            lines[m.i].push_back({nodes,m.t,m.x});
            lines[m.j].push_back({nodes+1,m.t,m.y});
            check(std::abs(m.W)<1,"singular spatial bond");
            bonds.push_back({nodes,nodes+1,std::atanh(m.W/rate),draw.uni(),true});
            nodes+=2;
        }
        const int space=int(bonds.size());
        const int star=nodes;
        for(int i=0;i<n;++i){
            auto& line=lines[i];
            int e=3*(layer*n+i);
            line.push_back({star,low,s.link_value(e,left)});
            line.push_back({star,high,s.link_value(e,right)});
            std::sort(line.begin(),line.end(),[](auto a,auto b){return a.t<b.t;});
            for(size_t k=1;k<line.size();++k){
                auto a=line[k-1],b=line[k];
                bonds.push_back({a.index,b.index,time_bias(a.x,b.x,b.t-a.t),draw.uni(),false});
            }
        }
        check(int(bonds.size())==3*space+2*n,"bond count");
        for(double alpha:{0.5,0.125,0.}){
            Sets graph(nodes+1,n);
            int spatial=0,temporal=0;
            vector<int> boundary;
            for(const auto& e:bonds){
                double p=keep(e.weight,alpha);
                check(p>=0 && p<=1+1e-13,"probability");
                if(e.draw>=p)continue;
                if(e.space)++spatial; else ++temporal;
                if(e.i==star || e.j==star)boundary.push_back(e.i==star?e.j:e.i);
                else graph.join(e.i,e.j);
            }
            // Count the roots connected even without the shared endpoint.
            int free_max=0,free_mass=0;
            for(int i=0;i<n;++i){
                int k=graph.head(i);
                free_max=std::max(free_max,graph.reads[k]);
                free_mass=std::max(free_mass,graph.vertices[k]);
            }
            for(int j:boundary)graph.join(j,star);
            int pieces=0,root_max=0,mass=0;
            for(int j=0;j<=nodes;++j)if(graph.head(j)==j && graph.reads[j]){
                ++pieces;
                root_max=std::max(root_max,graph.reads[j]);
                mass=std::max(mass,graph.vertices[j]);
            }
            std::cout<<row<<","<<layer<<","<<rate<<","<<span*s.dt<<","<<alpha
                     <<","<<space<<","<<spatial<<","<<temporal<<","<<free_max<<","<<free_mass
                     <<","<<graph.reads[graph.head(star)]<<","<<pieces<<","<<root_max<<","<<mass<<"\n";
        }
    }

public:
    ContactObserver(Sampler& src,int size,uint64_t seed):
        s(src),L(size),n(size*size),knots(seed+1000000),marks(seed+2000000),draw(seed+3000000){
        check(s.ne==3*L*n && s.np==s.ne && s.r==1 && s.ends==1,"open torus");
        std::cout<<"row,layer,rate,H,alpha,contacts,spatial,temporal,innerK,innerM,starK,pieces,maxK,maxM\n";
    }
    void measure(int row,int samples){
        for(int j=0;j<samples;++j){
            int layer=(row+j*L/samples)%L;
            vector<int> ids;
            auto hits=base(layer,ids);
            for(int rate=1;rate<=2;++rate){
                if(rate==2)augment(layer,ids,hits);
                for(int span=2;span<=s.grid/2;span*=2)record(row,layer,rate,span,hits);
            }
        }
    }
    void report()const{
        std::cerr<<"extra draws "<<count.draws<<" requests "<<count.requests<<"\n";
    }
};

int main(int argc,char**argv){
    try{
        if(argc==2 && std::string(argv[1])=="check"){
            double t,x,a;
            std::cout<<std::setprecision(16);
            while(std::cin>>t>>x>>a){
                double j=time_bias(Q{},Q{std::cos(x),std::sin(x),0,0},t);
                std::cout<<j<<" "<<keep(j,a)<<"\n";
            }
            return 0;
        }
        check(argc==9,"L seed T burn records stride Haar layers");
        int L=std::stoi(argv[1]);
        uint64_t seed=std::stoull(argv[2]);
        int T=std::stoi(argv[3]),burn=std::stoi(argv[4]),records=std::stoi(argv[5]);
        int stride=std::stoi(argv[6]),layers=std::stoi(argv[8]);
        check(layers>0 && layers<=L && stride>0,"sampling bounds");
        Sampler run(seed,1.,2*T,0.5,std::stoi(argv[7]),1,false);
        ContactObserver reader(run,L,seed);
        for(int k=0;k<burn;++k)run.sweep();
        run.report(burn);
        for(int i=1;i<=records;++i){
            for(int j=0;j<stride;++j)run.sweep();
            reader.measure(i,layers);
            if(i%32==0 || i==records){run.report(burn+i*stride);std::cout.flush();}
        }
        reader.report();
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
