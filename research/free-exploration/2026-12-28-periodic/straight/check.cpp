// Expand both sides in affine coordinates. Test repetitions as well as inversions.
#include "straight.hpp"
#include "../pairing/monomials.hpp"

namespace spin {
std::size_t checks=0,changes=0;
void check(const Normalize& norm,const Term& z){
    Poly v;
    norm.reduce(v,z,Q(1));
    if(v.size()!=1||v.find(z)==v.end())++changes;
    auto diff=Coordinates::polynomial(z,0,40);
    for(auto& [s,c]:v){
        insist(c.get_den()==1,"nonintegral");
        Poly u;
        norm.reduce(u,s,Q(1));
        insist(u.size()==1&&u.at(s)==1,"second pass");
        for(auto& [k,x]:Coordinates::polynomial(s,0,40))diff[k]-=x*c.get_num();
    }
    for(const auto& [k,x]:diff)insist(!x,"affine coordinates changed");
    ++checks;
}

void visit(const Normalize& norm,const Term& alphabet,Term& z,std::size_t first){
    check(norm,z);
    if(z.size()>=4)return;
    for(std::size_t j=first;j<alphabet.size();++j){
        z.push_back(alphabet[j]);
        visit(norm,alphabet,z,j);
        z.pop_back();
    }
}
}
int main(){
    using namespace spin;
    // Loops share the incoming link at this corner. Other ends remain distinct.
    Normalize norm({{1,2,3,4},{1,5,6,7},{1,8,9,10},{1,11,12,13},{1,14,15,16}});
    Term labels,z;
    for(int x:{3,4,10,16,22,28})for(int y:{3,4,10,16,22,28})if(x<y)append(labels,x,y);
    visit(norm,labels,z,0);
    int rejected=0;
    for(Term bad:{Term{0x031d},Term{0x0303},Term{0x0403},Term{0x0384}}){
        Poly u;
        try{norm.reduce(u,bad,1);}catch(const std::runtime_error&){++rejected;}
    }
    insist(changes&&rejected==4,"coverage");
    std::cout<<"affine "<<checks<<" changed "<<changes<<" rejected "<<rejected<<'\n';
}
