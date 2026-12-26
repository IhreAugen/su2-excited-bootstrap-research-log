"""Causal path rotations for a vector of Wilson signals. Directed rounding."""
from fractions import Fraction as Q
from bounds import check,sqrt_up,up,angle, Z, W, var, single_m,single_v,sheet_m,sheet_v


def shell(b,mu,C,A):
    d=Q(1,3)
    cost=b*mu+C/2+b*sqrt_up(A*(mu-d)/(b+d))
    return b/(b+mu),cost


def main():
    diag=4*(2*Q('.455')+Z)/(2+Z)
    local=Q(9,4)/(3+2*sqrt_up(2*diag))
    all_m=4*local
    all_v=2+(24+60*Z)/all_m
    print('opposite-link residual >=',-up(-local))
    for name,m,v,C,k in [('one',single_m,single_v,7,1),
                          ('plane',sheet_m,sheet_v,10,2),
                          ('parallel',sheet_m,sheet_v,12,2),
                          ('all',all_m,all_v,16,4)]:
        # 1.5 upper bound per edge for the square of the vacuum drift score.
        A=6*k/m
        print(name,'m >=',-up(-m),'mu <=',up(v/4),'C',C,'A <=',up(A))
        for w in (Q(0),Q(1,10),Q(1,2),Q(1),Q(2),Q(4),Q(10),Q(100),Q(1000),Q(10000)):
            def trial(b):
                a,D=shell(b,v/4,Q(C),A)
                return a/(w*w+D),b,a,D
            u,b,a,D=max(trial(Q(i,10)) for i in range(max(1,10*int(w)-300),10*int(w)+101))
            print('omega',w,'b',b,'a >=',-up(-a),'B <=',up(sqrt_up(D)),
                  'density >=',-up(-m*u/2,12),'rho <=',angle(w*w*u) if w else 'open')
        print('unit windows')
        rows=[]
        for i in range(1,501):
            a,D=shell(Q(i,20),v/4,Q(C),A)
            B=sqrt_up(D)
            rows.append((a,D,B,i))
        for tag in ['zero mean','static budget']:
            if tag=='zero mean':
                fn=lambda D,B:D/8+B/2
            else:
                if name in ('parallel','all'):continue
                fn=lambda D,B:4*(B+D/2)*var/m
            loss,i=max((a/(1+fn(D,B)),i) for a,D,B,i in rows)
            print(tag,'b',Q(i,20),'rho <=',angle(loss))
        a,D=shell(Q(3),v/4,Q(C),A)
        print('if global susceptibility S0 bounded, b=3, alpha >=',-up(-a),
              '2 B^2 / m <=',up(2*D/m),'residual fraction alpha/(1+2 B^2 S0 / m)')
        check(a>0 and D>0 and m>0,'active direction')


if __name__=='__main__':
    main()
