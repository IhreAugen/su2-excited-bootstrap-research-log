#pragma once
#include "radial.hpp"

// Conditional importance sampling with backward resampling.
// The old path supplies slot zero, all other slots are fresh.
struct Cloud {
    int count;
    vector<Q> swarm;
    vector<double> weights,back;
    explicit Cloud(int k):count(k),back(k){check(k>=2 && k<=128,"particle count");}
    static int choose(Rng& r,const double* w,int k){
        double norm=0;
        for(int l=0;l<k;++l)norm+=w[l];
        check(norm>0 && std::isfinite(norm),"particle normalization");
        double u=r.uni()*norm;
        for(int l=0;l<k-1;++l){
            if(u<w[l])return l;
            u-=w[l];
        }
        return k-1;
    }
    // strengths[j] is the four-vector v in 1+v.x, zero at free anchors.
    void refresh(Rng& r,const vector<double>& t,const vector<Q*>& path,
                 const vector<Q>& strengths){
        int size=int(t.size());
        swarm.resize(size*count);
        weights.resize(size*count);
        for(int i=0;i<size;++i){
            int pos=i*count;
            swarm[pos]=*path[i];
            for(int j=1;j<count;++j){
                if(!i)swarm[j]=r.haar();
                else{
                    int l=choose(r,weights.data()+pos-count,count);
                    swarm[pos+j]=free_step(swarm[pos-count+l],t[i]-t[i-1],r);
                }
            }
            for(int j=0;j<count;++j){
                weights[pos+j]=1+dot(swarm[pos+j],strengths[i]);
                check(weights[pos+j]>=0,"negative weight");
            }
        }
        for(int i=size-1;i>=0;--i){
            int pos=i*count;
            if(i==size-1)for(int l=0;l<count;++l)back[l]=weights[pos+l];
            else{
                double high=-INFINITY;
                for(int l=0;l<count;++l){
                    back[l]=image_log(angle(swarm[pos+l],*path[i+1]),t[i+1]-t[i]);
                    high=std::max(high,back[l]);
                }
                for(int l=0;l<count;++l)back[l]=weights[pos+l]*std::exp(back[l]-high);
            }
            *path[i]=swarm[pos+choose(r,back.data(),count)];
        }
    }
};

struct Knot { Q q; int mark=-1; };
using Knots=std::map<double,Knot>;

// Paths are filled lazily. Latent mesh values outside an accepted knot set
// can be forgotten only after completing a conditional redraw of the marks.
Q query(Knots& path,double time,Rng& r,BridgeCounts& counts){
    auto hi=path.lower_bound(time);
    check(hi!=path.end(),"time beyond the open interval");
    if(hi->first==time)return hi->second.q;
    check(hi!=path.begin(),"time before the open interval");
    auto lo=std::prev(hi);
    Q q=radial_bridge(lo->second.q,hi->second.q,time-lo->first,hi->first-time,r,counts);
    path.emplace_hint(hi,time,Knot{q});
    return q;
}

struct Mark {
    int i,j;
    Q a,b;
    // half trace x_i a x_j^* b
    Q field(int x,Q other)const{
        check(x==i || x==j,"mark incidence");
        return x==i?bar(b)*other*bar(a):b*other*a;
    }
};
struct Cross { int i,j,a,b; }; // a,b are signed one-based transverse IDs.

struct Environment {
    vector<Cross> active;
    std::map<int,Knots> fixed;
    Rng& shared;
    BridgeCounts counts;
    explicit Environment(Rng& rng):shared(rng){}
    Q at(int e,double t){
        Q q=query(fixed.at(std::abs(e)-1),t,shared,counts);
        return e>0?q:bar(q);
    }
    Mark get(const Cross& c,double t){
        return {c.i,c.j,at(c.a,t),at(c.b,t)};
    }
};

struct NormalPaths {
    vector<Knots> x;
    vector<Mark> marks;
    BridgeCounts counts;
    double dt,coupling;
    int grid;
    NormalPaths(int ne,int n,double spacing,double r):x(ne),dt(spacing),coupling(r),grid(n){}
    vector<Q> sample()const{
        vector<Q> val;
        for(const auto& path:x)for(int k=grid/4;k<=grid*3/4;++k)
            val.push_back(path.at(k*dt).q);
        return val;
    }
    void add(const Mark& m,double t,Q u,Q v){
        int id=int(marks.size());
        marks.push_back(m);
        check(x[m.i].emplace(t,Knot{u,id}).second && x[m.j].emplace(t,Knot{v,id}).second,
              "insertion time collision");
    }
    void poisson(Environment& env,Rng& r){
        NormalPaths fresh(int(x.size()),grid,dt,coupling);
        for(size_t i=0;i<x.size();++i)for(int k=0;k<=grid;++k)
            fresh.x[i].emplace(k*dt,x[i].at(k*dt));
        if(coupling>0)for(const auto& face:env.active){
            double t=0;
            while((t+=-std::log(r.uni())/(2*coupling))<dt*grid){
                Q u=query(x[face.i],t,r,counts),v=query(x[face.j],t,r,counts);
                Mark m=env.get(face,t);
                double weight=dot(m.field(m.i,v),u);
                if(2*r.uni()<1+weight)fresh.add(m,t,u,v);
            }
        }
        x.swap(fresh.x);
        marks.swap(fresh.marks);
    }
    void sweep(Rng& rng,Cloud& cloud){
        vector<double> times;
        vector<Q*> states;
        vector<Q> fields;
        for(int i=0;i<int(x.size());++i){
            times.clear();states.clear();fields.clear();
            for(auto& kv:x[i]){
                double t=kv.first;
                times.push_back(t);
                states.push_back(&kv.second.q);
                if(kv.second.mark<0)fields.push_back({0,0,0,0});
                else{
                    auto& m=marks[kv.second.mark];
                    int other=i==m.i?m.j:m.i;
                    fields.push_back(m.field(i,x[other].at(t).q));
                }
            }
            cloud.refresh(rng,times,states,fields);
        }
    }
};
