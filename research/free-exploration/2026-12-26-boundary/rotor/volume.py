"""Area supports summed over all three directions. Fixed r and a large-r envelope."""
from pathlib import Path
import sys
from fractions import Fraction as F
from math import isqrt
from supports import read_table, S, BIG, check

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"heat"))
from full import arc, fisher
from costs import gamma, pi, show, lower

# r_max, numerator of the supporting slope on L>=6, trace mixture, h, b, tangent
RUNS = (
    ("0.25",114,".995","7.758",".837","1.006"),
    ("0.3",114,".995","7.758",".801","1.008"),
    ("0.4",114,".995","7.758",".724","1.013"),
    ("0.5",114,".995","7.758",".640","1.022"),
    ("0.6",103,".99","5.375",".615","1.034"),
    ("0.75",91,".98","3.689",".593","1.061"),
    ("0.9",79,".955","2.327",".626","1.100"),
    ("1",72,   ".94","1.96",".660","1.127"),
    ("1.15",63,".915","1.578",".724","1.169"),
    ("1.3",56, ".895","1.376",".787","1.209"),
    ("1.5",48, ".875","1.224",".876","1.255"),
    ("1.75",41,".85","1.077",".980","1.313"),
    ("2",36,   ".83",".983","1.074","1.368"),
    ("2.5",28,".805",".886","1.260","1.456"),
    ("3",23,   ".785",".820","1.425","1.536"),
    ("4",17,   ".755",".735","1.714","1.676"),
    ("5",13,   ".735",".687","1.982","1.784"),
    ("6",12,   ".71",".633","2.176","1.935"),
    ("7",12,   ".685",".585","2.330","2.132"),
    ("8",12,   ".665",".550","2.473","2.362"),
    ("9",12,   ".645",".518","2.613","2.648"),
    ("10",12,  ".625",".488","2.754","3.029"),
)
SECOND = (("1",73,".935","1.866",".644","1.129"),)


def fixed(tab, diag, params):
    r,k,l,h,b,v = map(F,params)
    a,C = fisher(l,h)
    H = arc(a*gamma)
    time = pi/(a*gamma*b)
    intercept = 1-diag*(1-tab[int(k)])
    slope = diag/S*k/100
    s = 1-r*(1-H)*slope
    check(s>0 and v>=1,"curvature of tangent")
    correction = (1+b*b/v**2-2*s*v)**2/(4*s)
    maximum = v-1+b*b*(1-1/v)-s*(v*v-1)+correction
    charge = 6*time*((1-H)*r*intercept+maximum/C)
    print(r, int(k), show(time), show(charge))
    return time,charge


# Switch times in hundredths. Each entry is a certified (l,h), not a fit to data.
STEPS = (
    (0,"0","0"),(6,".1",".052"),(15,".2",".109"),(23,".3",".1736"),
    (31,".4",".2483"),(39,".5",".3385"),(46,".6",".4536"),
    (54,".7",".6133"),(63,".8",".8687"),(75,".9","1.4219"),
    (88,".95","2.1867"),(102,".98","3.689"),(125,"1","0"),
)


def universal(rate=12800, end=12):
    # Lower Z,Y, upper Y, and lower exp(-3s). Scale for all arrays.
    unit = 10**24
    def floor(x):
        return x*unit//1
    def ceil(x):
        return -((-x*unit)//1)
    def step(x):
        u = F(1)
        for j in range(8,0,-1):
            u = 1+x*u/j
        check(0<x<F(1,100),"positive series tail")
        return floor(u),ceil(u+2*x**9/362880)
    def mul(x,y):
        return x*y//unit
    def over(x,y):
        return -((-x*y)//unit)
    def root_ratio(a,b):
        return isqrt(a*unit**2//b)+1
    rows = {j*rate//100:fisher(F(l),F(h)) for j,l,h in STEPS}
    check(rate%100 == 0 and end>=2, "mesh")
    Z = expm = unit
    yl = yu = total = max_ratio = 0
    _,upper_decay = step(F(3,rate))
    for i in range(end*rate):
        if i in rows:
            a,C = rows[i]
            el,eu = step(a*gamma/rate)
            cl,cu = floor(C),ceil(C)
        y1 = over(yu,eu)+over(cu,eu-unit)
        expm = expm*unit//upper_decay
        top = unit-expm
        if i == 0:
            # w/Y <= 3/(8 gamma/3) and wY/(Z-1) <= 8/rate at the origin.
            total += root_ratio(9*179,8*263)
            max_ratio = ceil(F(8,rate))
        else:
            total += root_ratio(top,yl)
            max_ratio = max(max_ratio,over(top,y1)*unit//(Z-unit)+1)
        yl = mul(yl,el)+mul(cl,el-unit)
        yu = y1
        Z = mul(Z,el)
    check(a==F(3,2) and C<F(2), "terminal regime")
    max_ratio = max(max_ratio,yu*unit//(Z-unit)+1,ceil(C))
    tail = 2/(gamma*a*lower(F(yl,unit)))
    integral = 12*(F(total,unit*rate)+tail)
    print("large-r: mesh, end, ceilings of 12I, wY/(Z-1), pi/gamma",
          rate,end,show(integral),show(F(max_ratio,unit)),show(pi/gamma))
    return integral,F(max_ratio,unit)


if __name__ == "__main__":
    tab = read_table(HERE/"supports.txt")
    print("r ceiling, k, ceil(T*1e10), ceil(D*1e10)")
    for diag, rows in [(S,RUNS),(BIG,SECOND)]:
        print("squared floor",diag)
        for params in rows:
            fixed(tab,diag,params)
    charge, ratio = universal()
    check(charge < F(9618,1000) and ratio < F(1889,1000), "global constants")
    check(ratio*F(727,1000)**2<1 and pi/gamma<F(2139,1000), "large-r envelope")
