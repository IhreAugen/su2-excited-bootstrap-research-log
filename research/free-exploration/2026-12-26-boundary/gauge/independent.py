"""Optional numerical check by images of a real Gaussian, no character recurrence."""
import math
from pathlib import Path
from fractions import Fraction
from scipy.integrate import quad


def heat(theta, s):
    # theta in (0,pi), k=0 is paired with k=-1 close to the antipode.
    if theta < 0.5*math.pi:
        total = math.fsum((theta+2*math.pi*k)*math.exp(-(theta+2*math.pi*k)**2/(4*s))
                          for k in range(-8,9))
    else:
        u = math.pi-theta
        total = 0.
        for k in range(8):
            b = (2*k+1)*math.pi
            total += math.exp(-(b-u)**2/(4*s))*(-2*u-(b+u)*math.expm1(-b*u/s))
    return math.exp(s)*math.sqrt(math.pi/s)*total/(4*s*math.sin(theta))


def integrate(dt):
    s=dt/24
    def moment(n):
        def integrand(x):
            return math.sin(x)**2*heat(x,s)**n
        value, _ = quad(integrand,0.,math.pi,epsabs=1e-13,epsrel=1e-11,
                        points=[math.pi-k*s for k in (1,4,16) if k*s<math.pi])
        return value*(2/math.pi)
    return moment(1),1/moment(-1)


if __name__=='__main__':
    for line in Path(__file__).with_name('mixed.txt').read_text().splitlines():
        parts=line.split()
        dt=float(Fraction(parts[1]))
        mass,value=integrate(dt)
        lo,hi=map(float, parts[-2:])
        if abs(mass-1)>2e-10 or not lo<value<hi:
            raise ValueError((dt,mass,value,lo,hi))
        print('delay',parts[1],'image sum mass %.9g estimate %.9g inside bounds'%(mass,value))
