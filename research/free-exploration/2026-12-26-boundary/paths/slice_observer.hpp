#pragma once
// Full continuous-time path score with the middle plane pinned through T/2.
// Input words contain exactly one imaginary insertion. Evaluate all three
// choices of imaginary unit and the corresponding hidden gradients together.
#include "slope.hpp"

struct SliceObserver {
    static constexpr int PIN=1000000;
    static constexpr Q zero{0,0,0,0};
    static constexpr Q basis[3]={{0,1,0,0},{0,0,1,0},{0,0,0,1}};
    struct Word {
        vector<int> entries;
        int sign=0; // cyclically move the pin to the front
        void read(){
            int n;std::cin>>n;
            check(n>0&&n<32,"word length");
            for(int k=0;k<n;k++){
                int j;std::cin>>j;
                check(j!=0,"zero link");
                if(std::abs(j)==PIN){
                    check(!sign,"two pins"); sign=j>0?1:-1;
                    entries.push_back(0);
                }else entries.push_back(j);
            }
            if(sign){
                auto it=std::find(entries.begin(),entries.end(),0);
                std::rotate(entries.begin(),it,entries.end());
                entries.erase(entries.begin());
            }
        }
    };
    struct Term {
        double coefficient=0;
        vector<Word> words;
        int length=0;
        Q value(const vector<Q>& u,int target=-1,int axis=0)const{
            double real=coefficient;
            Q vec=zero;
            int i=0;
            for(const auto& w:words){
                Q q;
                for(int k:w.entries){
                    Q x=u[std::abs(k)-1];
                    if(i==target)x=basis[axis]*x;
                    q=q*(k<0?bar(x):x);++i;
                }
                if(w.sign) vec=-w.sign*Q{0,q.x,q.y,q.z};
                else real*=q.w;
            }
            return real*vec;
        }
    };
    struct Column {
        vector<Term> terms;
        Q val=zero;
        vector<Q> grad;
        void read(const vector<int>& sign){
            int n;std::cin>>n;
            check(n>0&&n<100000,"column size");
            terms.resize(n);
            for(auto& t:terms){
                int k;std::cin>>t.coefficient>>k;
                check(k>0&&k<5,"trace count");
                t.words.resize(k);
                int pins=0;
                for(auto& w:t.words){
                    w.read();pins+=(w.sign!=0);
                    for(int e:w.entries)
                        check(std::abs(e)<=int(sign.size())&&!sign[std::abs(e)-1],"column support");
                    t.length+=w.entries.size();
                }
                check(pins==1,"exactly one pin required");
            }
            grad.resize(3*sign.size());
        }
        void evaluate(const vector<Q>& u){
            std::fill(grad.begin(),grad.end(),zero);
            val=zero;
            for(const auto& t:terms){
                val=val+t.value(u);
                int k=0;
                for(const auto& w:t.words)for(int e:w.entries){
                    int p=3*(std::abs(e)-1);
                    for(int j=0;j<3;j++) grad[p+j]=grad[p+j]+t.value(u,k,j);
                    ++k;
                }
            }
        }
    };
    vector<int> sign;
    vector<double> v;
    vector<Column> columns;
    int half=0;
    double mid=0;

    void initialize(int ne,int size,double T,int count,int ncol,vector<Face>& faces){
        mid=T/2;half=size/2;
        check(count>0&&count<ne && ncol>=1 && ncol<=12,"slice flags");
        sign.resize(ne);v.resize(ne);
        double len=0;
        for(int j=0;j<count;j++){
            int e,a;double b;
            std::cin>>e>>a>>b;
            check(e>0&&e<=ne&&std::abs(a)==1&&!sign[e-1],"visible index");
            sign[e-1]=a;
            v[e-1]=b*a; // input is the ambient derivative at q=sign*I
            len+=b*b;
        }
        check(std::abs(len-1)<1.e-10,"probe norm");
        // The second table is used only for events before the pin.
        int np=faces.size();
        for(int j=0;j<np;j++){
            const Face& f=faces[j];
            Face restricted;restricted.sign=f.sign;
            for(int k=0;k<f.size;k++){
                int e=f.wires[k],s=sign[std::abs(e)-1];
                if(s)restricted.sign*=s;
                else restricted.wires[restricted.size++]=e;
            }
            faces.push_back(restricted);
        }
        columns.resize(ncol);
        for(auto& c:columns)c.read(sign);
        check(bool(std::cin),"missing column");
    }
    // Left infinitesimal rotations on X, with arbitrary negative arm already
    // integrated out of the partial derivative.
    Q action_score(const Face& f,const Event& event)const{
        Q q;
        for(int k=0;k<f.size;k++){
            Q x=event.nodes[k]->q;
            q=q*(f.wires[k]>0?x:bar(x));
        }
        Q ans=zero;
        for(int k=0;k<f.size;k++){
            int e=f.wires[k]; double a=v[std::abs(e)-1];
            if(a==0)continue;
            // Forward: i q. Reverse: -bar(q) i. Move i to the front.
            int start=k+(e<0);
            Q t;
            for(int l=0;l<f.size;l++){
                int j=(start+l)%f.size;
                Q x=event.nodes[j]->q;
                t=t*(f.wires[j]>0?x:bar(x));
            }
            ans=ans+((e>0?-1:1)*a*f.sign)*Q{0,t.x,t.y,t.z};
        }
        return (1/(1+f.sign*q.w))*ans;
    }
    void measure(const vector<Path>& paths,const vector<Face>& faces,
                 const vector<std::unique_ptr<Event>>& events,int it){
        vector<Q> u(paths.size());
        Q score=zero,longer=zero,wide=zero;
        auto w=[&](double t, double width){return std::max(0.,1-(t-mid)/width);};
        for(size_t i=0;i<u.size();i++){
            auto pos=paths[i].find(mid);
            check(pos!=paths[i].end(),"missing reading node");
            u[i]=pos->second.q;
            if(v[i]==0)continue;
            check(u[i].w==sign[i],"fixed start moved");
            auto stop=paths[i].end();
            for(auto next=std::next(pos);next!=stop&&pos->first<mid+2;pos=next,++next){
                double h=next->first-pos->first;
                Q x=pos->second.q,y=next->second.q,z=y*bar(x);
                Q t=(v[i]*heat_slope(angle(x,y),h))*Q{0,z.x,z.y,z.z};
                score=score+(w(pos->first,1)-w(next->first,1))*t;
                longer=longer+(w(pos->first,2)-w(next->first,2))*t;
            }
        }
        for(const auto& ptr:events)if(ptr->t>mid){
            Q event=action_score(faces[ptr->p],*ptr);
            wide=wide+event;
            score=score+w(ptr->t,1)*event;
            longer=longer+w(ptr->t,2)*event;
        }
        std::cout<<it<<","<<events.size();
        for(Q x:{score,longer,wide})std::cout<<","<<x.x<<","<<x.y<<","<<x.z;
        for(auto& c:columns){
            c.evaluate(u);
            std::cout<<","<<c.val.x<<","<<c.val.y<<","<<c.val.z;
        }
        for(size_t i=0;i<columns.size();i++)for(size_t j=i;j<columns.size();j++){
            double energy=0;
            for(size_t k=0;k<3*u.size();k++)energy+=dot(columns[i].grad[k],columns[j].grad[k]);
            std::cout<<","<<energy/3;
        }
        std::cout<<"\n";
    }
};
