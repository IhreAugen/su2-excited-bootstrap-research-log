"""Time and action enclosures for static and moving square sheets."""
from fractions import Fraction as F
from pathlib import Path
import sys
from supports import check, read_table, BIG, S
from interval import UNIT, box, span

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"heat"))
from full import fisher
from costs import show

ONE, TWO, FOUR = map(box,(1,2,4))
A, CC = fisher(F(14,15),F("1.838"))
check(A == F(22,15), "heat rate")
C = box(CC)
UNIT_K = box(8,3)


def node(i, n):
    # x=(i/n)^2, u=1-x^2. Compute the geometric sums before rounding.
    d = n**4
    u = d-i**4
    z = box(u**44,d**44)
    ym = box(d**45-u**45,d**45)
    def series(k):
        if i == 0:
            return box(k)
        return box(d**k-u**k,(d-u)*d**(k-1))
    s44, s30 = series(44),series(30)
    return z, ym, ONE+z/s44, box(u**21,d**21), s44, s30


def mesh(n):
    left = node(0,n)
    for i in range(n):
        right = node(i+1,n)
        # z and the powers decrease, ym increases. z/S_44 is increasing in u.
        z, ym, r, u21, s44, s30 = (span(a,b) if j==1 else span(b,a)
                                    for j,(a,b) in enumerate(zip(left,right)))
        xstep = box(2*i+1,n*n)
        z0 = z.lo * 1000 // UNIT
        yield z0,z,ONE-z,ym,r,xstep*u21/s44.root(),xstep*u21/s30.root()
        left = right


def magnetic(tab, k, ym, kind):
    b, w = tab[k]
    theta = ONE-b*ym
    check(theta.lo >= 0 and theta.hi <= UNIT,"unused Gauss weight")
    if kind == "static":
        gain = theta/(FOUR*theta+TWO)
        gamma = ONE+TWO/(FOUR/(ONE+gain)+box(5,6))
    elif kind == "moving":
        gain = theta/(FOUR*theta+ONE)
        gamma = ONE+ONE/(FOUR/(ONE+gain)+ONE)
    else:
        gamma = ONE
    return w, b, gamma


def static(tab, n):
    eta = box(89,109)
    factor = box(88)*eta.root()/box(A)
    time, cost = box(0), box(0)
    J, budget, angle = box(0), box(0), box(0)
    for j,z,y,ym,r,measure,_ in mesh(n):
        k = 48+(26*j+500)//1000
        p = box(294000+32*j,1000000)
        w,b,gamma = magnetic(tab,k,ym,"static")
        speed = gamma-b*r+TWO*p*(gamma-b*ym).root()+p*p*y
        dt = factor*measure/speed.root()
        time = time+dt
        cost = cost+TWO*dt*(w*ym+p*p*y/C)
        J = J+dt*ym
        budget = budget+dt*ym*b
        angle = angle+dt*p*p*y/C
    # Same initial density for all s. Interpolate two support lines once.
    first = budget.floor()/J.ceil()
    last = budget.ceil()/J.floor()
    for k in range(30,76):
        if tab[k][0].ceil() <= first and tab[k+1][0].floor() >= last:
            b,w = tab[k]
            a,v = tab[k+1]
            ratio = (budget/J-b)/(a-b)
            check(ratio.hi <= UNIT,"slope interpolation")
            return time,cost,TWO*(J*(w-ratio*(w-v))+angle),k
    raise ArithmeticError("unresolved slope interval")


def dynamic(tab, n, kind, penalties):
    eta = box(9,10) if kind == "moving" else ONE
    factor = box(120)*eta
    time = [box(0) for xi in penalties]
    cost = time.copy()
    for j,z,y,ym,r,_,measure in mesh(n):
        if kind == "moving":
            k = 41+(34000*j-5*j*j+500000)//1000000
            q = box(5700,10000+9*j)
        else:
            k = 33+(55*j+1000)//2000
            q = box(800,1000+j)
        w0,b,gamma = magnetic(tab,k,ym,kind)
        h = ONE+C*y*q
        slope = ONE+z*C*q*(ONE+h)/(h*h)
        B = eta*(gamma*slope-b*r)
        D = C*y+UNIT_K*z
        w = w0*r+gamma*z*C*q*q/(h*h)
        root = (y*B).root()
        mass = factor*measure
        for i, xi in enumerate(penalties):
            v = y*w+xi
            speed = (y*B+eta*v*D).root()
            dt = mass/speed
            time[i] = time[i]+dt
            cost[i] = cost[i]+mass*TWO*v/(root+speed)-xi*dt
    return time,cost


def report(label, t, d):
    print(label, t.floor()*10**10//1, show(t.ceil()), d.floor()*10**10//1, show(d.ceil()), flush=True)


def main(n):
    rows = read_table(HERE/"supports.txt")
    print("mesh",n,"heat",A,CC)
    print("time low/high and action low/high: outward at 1e-10")
    for diag in [S,BIG]:
        tab = {k:(box(F(k,50)*diag/S),box(2*(1-diag*(1-d)))) for k,d in rows.items()}
        print("diagonal squared",diag)
        t,point,joint,k = static(tab,n)
        report("static",t,point)
        report("joint "+str(k),t,joint)
        values = ["4","1.1",".1",".02",".001",".0001"]
        for mode in ["moving","general"]:
            ts, ds = dynamic(tab,n,mode,[box(F(s)) for s in values])
            for s,t,d in zip(values,ts,ds):
                report(mode+" "+s,t,d)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv)>1 else 16384)
