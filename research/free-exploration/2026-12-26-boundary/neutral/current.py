"""Bounds for the Stratonovich area carried by one edge or a plaquette."""
from fractions import Fraction as Q
from bounds import angle,up,sqrt_up,check


def main():
    w=Q(455,1000)
    z=Q(373,1000)
    # See REFLECTION. Improve c by averaging the winding links.
    c=Q('.1815')
    check(Q('.7462')**6/(5*Q(7,8)**4)+Q('.35')**2<=c,'winding')
    diag=4*(2*w+z)/(2+z)
    print('averaged diagonal <=',up(diag),'neighbor term <=',c)
    arbitrary=4/(4+4*sqrt_up(Q(8)))
    print('left current variable coefficient, fraction >=',-up(-arbitrary),'rho <=',angle(arbitrary))
    for title,off,mult in [('one',2,Q(3,4)),('plane',2,Q(3,4)+c),('any',4,2*(Q(3,4)+c))]:
        C=diag+off
        cost=12+4*sqrt_up(2*C)
        # D=4 sum(a_ep)^2. E|curl|^2 >= 4*(2+1/4)*sum(a_ep)^2.
        eps=9/(cost*mult)
        print(title,'C <=',up(C),'cost <=',up(cost),'m multiplier <=',mult,
              'fraction >=',-up(-eps),'rho <=',angle(eps),
              'residual per coefficient/time >=',-up(-Q(9,2)/cost))
        check(0<eps<1,'fraction')
    # Any stationary star geometry with all specified plaquettes complete;
    # upper m <=4, lower B >=8, derivative ratio <=10.
    for title,off,mult in [('one',2,1),('plane',2,2),('any',4,4)]:
        eps=8/((14+4*sqrt_up(Q(2)*(4+off)))*mult)
        print('static general',title,'fraction >=',-up(-eps),'rho <=',angle(eps))


if __name__=='__main__':
    main()
