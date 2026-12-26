"""Rational arithmetic for unsummed background kernels and the marked mass."""
from fractions import Fraction as Q
from boundary import g,ceiling
import balanced

settings=dict(z=Q(57,50),a=Q(1,1000),loss=Q(3,125),branch=Q(57,1000),
              E=(556455,850355,1387170),P=(824220,1160275,1153062,1098660,1055870))


def run():
    tau=settings['a']
    radius=Q(11,100)
    b=Q(9,50)
    t=Q(77,1000)
    f=(4*radius/3+b*b)/(1-tau/3)
    g.require(f<=b and 2*b+tau/3<1,'log majorant')
    c=Q(9,64)*b
    low=Q(3,4)*(1-2*b*t)
    high=Q(9,4)*(1-2*b-(1-t)*c/t)
    end=b/(8*(1-2*b-tau/3))
    loss=Q(3,4)-min(low,high)
    g.require(end<t and loss<=settings['loss'],'two charge blocks')
    print('log iterate',f,'vs',b,'closure cost',end,'vs',t)
    print('rates low and high',low,high,'max loss',loss)
    y,total,m=balanced.setup(**settings)
    g.require(y<settings['branch'] and total<1 and max(m.values())<1,'core')
    print('branch, maximum growth and root upper billionths',ceiling(y),
          ceiling(max(m.values())),ceiling(total))
    # n >= 18 k. After the distance cost at least (251/250)^n remains.
    step=Q(251,250)
    g.require(settings['z']**18*radius>step**37,'remove event tilt')
    n=1
    while (n+1)**2>n*n*step:
        n+=1
    val=(Q(37,18)*n)**2/step**n*total
    print('two ordered marks max at',n,'upper',ceiling(val,1))
    g.require(val<150000,'prefactor')


if __name__=='__main__':
    run()
