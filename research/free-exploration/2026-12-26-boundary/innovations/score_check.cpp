// Check mode 3 without sampling. The control evaluates signed raw words,
// including the explicit pin, rather than the observer's cyclic reduction.
#include <fstream>
#include <sstream>
#include "../paths/brownian.hpp"
struct Face { int sign=1,size=0; array<int,4> wires{}; };
struct Event;
struct Node { Q q; Event* event=nullptr; };
using Path=std::map<double,Node>;
struct Event { int p; double t; array<Node*,4> nodes{}; };
#include "../paths/slice_observer.hpp"

struct Raw {
    double coeff;
    vector<vector<int>> words;
    void read(std::istream& stream) {
        int count;
        stream>>coeff>>count;
        words.resize(count);
        for(auto& w:words) {
            int m;
            stream>>m;
            w.resize(m);
            for(int& e:w)stream>>e;
        }
    }
    double value(const vector<Q>& q,Q axis)const {
        double r=coeff;
        for(const auto& w:words){
            Q t;
            for(int k:w) {
                Q p=std::abs(k)==1000000?axis:q[std::abs(k)-1];
                t=t*(k>0?p:bar(p));
            }
            r*=t.w;
        }
        return r;
    }
};

Q turn(Q x,int axis,double angle) {
    Q v=std::sin(angle)*SliceObserver::basis[axis];v.w=std::cos(angle);
    return v*x;
}

double entry(Q x,int k) {
    return k==0?x.x:(k==1?x.y:x.z);
}

int main() {
    try {
        int ne,np,nx,d;
        std::cin>>ne>>np>>nx>>d;
        check(bool(std::cin),"missing geometry");
        vector<Face> faces(np);
        for(auto& f:faces){
            std::cin>>f.sign>>f.size;
            for(int j=0;j<f.size;j++)std::cin>>f.wires[j];
        }
        std::ostringstream input;
        input<<std::cin.rdbuf();
        std::istringstream a(input.str()),b(input.str());
        SliceObserver obs;
        auto old=std::cin.rdbuf(a.rdbuf());
        obs.initialize(ne,16,8,nx,d,faces);
        std::cin.rdbuf(old);
        vector<double> v(ne);
        for(int j=0;j<nx;j++){
            int e,s;
            double r;
            b>>e>>s>>r;
            v[e-1]=s*r;
        }
        vector<vector<Raw>> terms(d);
        for(auto& z:terms){
            int m;b>>m;
            z.resize(m);
            for(auto& t:z)t.read(b);
        }
        check(bool(b),"test data");
        Rng rng(23452);
        vector<Q> q(ne);
        for(auto& x:q)x=rng.haar();
        double eps=2.e-6,worst=0,grad=0,fn=0;
        int count=0,cnt=0;
        for(int i=0;i<np;++i){
            const Face& f=faces[i];
            Event e;
            Node sample[4];
            e.t=5;e.p=i;
            bool changed=false;
            for(int j=0;j<f.size;j++) {
                int id=std::abs(f.wires[j])-1;
                sample[j].q=q[id];
                e.nodes[j]=sample+j;
                changed|=(v[id]!=0);
            }
            if(!changed)continue;
            Q score=obs.action_score(f,e);
            for(int k=0;k<3;k++){
                auto action=[&](double step){
                    Q z;
                    for(int j=0;j<f.size;j++){
                        int id=std::abs(f.wires[j])-1;
                        Q x=turn(q[id],k,step*v[id]);
                        z=z*(f.wires[j]>0?x:bar(x));
                    }
                    return std::log1p(f.sign*z.w);
                };
                double x=(action(eps)-action(-eps))/(2*eps);
                check(std::isfinite(x)&&std::isfinite(entry(score,k)),"finite score");
                worst=std::max(worst,std::abs(x-entry(score,k)));
                count++;
            }
        }
        for(int c=0;c<d;c++){
            auto& p=obs.columns[c];
            p.evaluate(q);
            for(int k=0;k<3;k++) {
                auto value=[&](){
                    double x=0;
                    for(auto& t:terms[c])x+=t.value(q,SliceObserver::basis[k]);
                    return x;
                };
                fn=std::max(fn,std::abs(value()-entry(p.val,k)));
                for(int j=0;j<ne;++j)for(int a=0;a<3;++a){
                    Q x=q[j];
                    q[j]=turn(x,a,eps);double y=value();
                    q[j]=turn(x,a,-eps);double z=value();
                    q[j]=x;
                    grad=std::max(grad,std::abs((y-z)/(2*eps)-entry(p.grad[3*j+a],k)));
                    cnt++;
                }
            }
        }
        std::cout<<"columns "<<d<<" value "<<fn<<" gradients "<<cnt<<" max err "<<grad
                 <<" action scores "<<count<<" max err "<<worst<<"\n";
        check(count>0&&fn<1.e-12&&grad<1.e-7&&worst<1.e-7,"continuous test");
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
    return 0;
}
