"""Reflection transfer tests for the original uniform torus."""
from bounds import Q,check,up,sqrt_up


def poly(v):
    z=[0]*(len(v)+2)
    for i,x in enumerate(v):
        for j,c in enumerate([1,-2,1]):z[i+j]+=x*c
    return z


def verify():
    # 1/5 majorants of gamma_1^2/S and gamma_2/S at L=6.
    a=[0]*11
    for i in range(5):
        a[i]+=2
        a[i+6]+=2
    for j in [1,5,5,9]:a[j]-=5
    check(poly([2,1,2,5,10,5,2,1,2])==a,'squares')
    check(poly([2,1,2])==[2,-3,2,-3,2],'linear')
    print('coefficient identities',a,[2,-3,2,-3,2])


def main():
    verify()
    for name,D in [('Ward',5*(1-1/(1+sqrt_up(8*Q('.7462'))))/12),
                   ('Ward, no improved W',5*(1-1/(1+sqrt_up(Q(8))))/12),
                   ('one face',1/Q('.50973905')-1),
                   ('plane',1/Q('.41041792')-1),
                   ('independent coefficient',sqrt_up(8*Q('.7462')))]:
        print(name,'excess <=',up(D))
        for t in (1,2,3,4,6,9,13,16,21,32):
            p=Q(1,2 if t==1 else max(5,2*t-1))
            r=Q(1,max(5,2*t-1))
            print(t,'both <=',min(1,up(D*p)),'one <=',min(1,up(sqrt_up(D*r))))
        if name.startswith('Ward'):check(16*D<5,'quarter')
    print('isotropic face directions in one plane')
    # Independent scalar moment comparison via fixed aligned vacuum factor.
    cases=[('one',Q('3.784689'),7),('plane',Q('5.12289563'),10)]
    for name,mu,C in cases:
        l=mu+sqrt_up(Q(C,2))
        for d in (1,2,3,4,6,10,20):
            r=Q(1,max(5,2*d-1))
            cutoff=max(l,l*(1+16*r)/2)
            print(name,'distance',d,'mean <=',up(l),'sufficient frequency >=',up(cutoff))


if __name__=='__main__':
    main()
