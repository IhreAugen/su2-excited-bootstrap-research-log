"""Certified temporal alias upper bounds for separated Wilson planes."""
from fractions import Fraction as Q
from bounds import check,up
from cone import green


def lower_pi():
    def atan(a,n):return sum((-1)**i*Q(a)**(2*i+1)/(2*i+1) for i in range(n))
    pi=16*atan(Q(1,5),12)-4*atan(Q(1,239),5)
    check(pi>Q('3.14159265358979'),'Machin lower')
    return Q('3.14159265358979')


def term(L,w,j):
    s,z=green(w)
    return 4*(1-4/w**2)*(s**j+s**(L-j))/(w**2*(1-s**L)*z)


def alias(L,h,j,n=40):
    check(1<=j<=L//2 and L>=6,'pitch')
    w=2*lower_pi()/h
    vals=[term(L,w*i,j) for i in range(1,n+1)]
    # Positive resolvent sum starts at a walk of j steps, with frequency power 2j+2.
    bound=2*(sum(vals)+vals[0]/((2*j+1)*n**(2*j+1)))
    return bound


def main():
    for h in [Q(1,2),Q(1,4)]:
        for L in (6,8):
            vals=[]
            for j in range(1,L//2+1):
                b=alias(L,h,j)
                check(0<b<=alias(L,h,j,1),'tail comparison')
                vals.append(b)
                print('L',L,'h',h,'d',j,'bias <=',up(b,22),float(up(b,22)))
            b=2*sum(vals)-vals[-1]
            print('alias, sum over all other layers <=',float(up(b,15)))
    # Moment bound for the diagonal, using m<=8 and w_min>=2pi/h.
    for h in (Q(1,2),Q(1,4)):
        print('diagonal',h,'<=',up(h*h*8/24))


if __name__=='__main__':
    main()
