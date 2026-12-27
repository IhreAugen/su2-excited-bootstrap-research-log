"""Numerical comparison in angle coordinates with the unsimplified maxima."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np

HERE = Path(__file__).resolve().parent
MESH = 16384


def schedule():
    den = MESH**4
    return np.array([1000*(den-j**4)**44//den**44 for j in range(1,MESH+1)])


def test(count, shifts, tab, sigma, mode, penalty):
    a, C = 22/15, 46149688/47265625
    angle = np.pi*(np.arange(count)+.5)/(2*count)
    z = np.cos(angle)**2
    y = np.sin(angle)**2
    s = -np.log1p(-y)/a
    ym = -np.expm1(-1.5*s)
    ratio = ym/y
    m = np.floor(MESH*(-np.expm1(-s/30))**.25).astype(int)
    j = shifts[m]
    if mode in ("static","joint"):
        k = 48+(26*j+500)//1000
    elif mode == "moving":
        k = 41+(34000*j-5*j*j+500000)//1000000
    else:
        k = 33+(55*j+1000)//2000
    omega = 2*(1-sigma+sigma*tab[k])
    b = k/50*sigma/.9114
    theta = 1-b*ym
    if np.min(theta) <= 0:
        raise ArithmeticError("negative weight")
    if mode in ("static","joint"):
        gamma = 1+2/(4*(4*theta+2)/(5*theta+2)+5/6)
        p = .294+.000032*j
        eta = 89/109
        dv = gamma-b*ratio+2*p*np.sqrt(gamma-b*ym)+y*p*p
        speed = np.sqrt(dv*y/z/eta)
        kappa = p/(C*np.sqrt(gamma-b*ym))
        x = z*kappa/(1+C*y*kappa)
        charge = 2*((omega+b*kappa)*ym+eta*speed**2*x-gamma*(kappa-x))
        multiplicity = 1
    else:
        if mode == "moving":
            eta = .9
            gamma = 1+1/(4*(4*theta+1)/(5*theta+1)+1)
            q = .57/(1+.0009*j)
        else:
            eta, gamma, q = 1,1,.8/(1+.001*j)
        # Differentiate H directly. Find the maximum of the tangent bound.
        value = q*(1+C*q)/(1+C*y*q)
        deriv = (1+2*C*q+C*C*y*q*q)/(1+C*y*q)**2
        w = omega*ratio + gamma*(deriv*q-value)
        B = eta*(gamma*deriv-b*ratio)
        D = C*y+(8/3)*z
        Q = np.sqrt(y*B+eta*D*(w*y+penalty))
        speed = Q/eta*np.sqrt(-np.expm1(-s)/z)
        kappa = (Q/np.sqrt(B*y)-1)/D
        velocity = eta*speed**2/(-np.expm1(-s))*z*kappa/(1+D*kappa)
        charge = (omega+b*kappa)*ym+velocity-gamma*y*(value+deriv*(kappa-q))
        x = z*kappa/(1+C*y*kappa)
        raw = (omega+b*kappa)*ym+velocity-gamma*(kappa-x)
        if np.max(raw-charge)>1e-8:
            raise ArithmeticError("tangent sign")
        multiplicity = 2
    dt = multiplicity*np.tan(angle)/speed*(np.pi/(a*count))
    if mode == "joint":
        index = np.dot(dt*ym,k)/np.dot(dt,ym)
        w_new = 2*(1-sigma+sigma*np.interp(index,np.arange(len(tab)),tab))
        charge += 2*(w_new-omega)*ym
    return dt.sum(), np.dot(dt,charge)


if __name__ == "__main__":
    tab = np.zeros(115)
    for line in (HERE/"supports.txt").read_text().splitlines():
        if line.startswith("line "):
            _, k, d, _ = line.split()
            tab[int(k)] = int(d)/1e5
    cells = schedule()
    rows = (HERE/"times.txt").read_text().splitlines()
    if int(rows[0].split()[1]) != MESH:
        raise ArithmeticError("schedule")
    for line in rows[2:]:
        if line.startswith("diagonal"):
            sigma = float(F(line.split()[-1]))
            print("sigma squared",sigma)
            continue
        label = line.split()
        name = label[0]
        xi = float(label[1]) if name not in ("static","joint") else 0
        t,d = test(131072,cells,tab,sigma,name,xi)
        lo,hi,l,h = (int(x)/1e10 for x in label[-4:])
        if not lo <= t <= hi or not l <= d <= h:
            raise ArithmeticError((name, xi, t, d))
        print(name,xi,round(float(t),6),round(float(d),6))
