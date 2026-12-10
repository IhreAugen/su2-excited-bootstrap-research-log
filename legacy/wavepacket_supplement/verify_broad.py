"""Check the rational constants of the constructive (large) local test space."""
from fractions import Fraction as F
from math import isqrt
r=F(1,200)
k=F(3,50); kd=F(1,8); d=F(2,9)
def check(test,where):
    if not test: raise ArithmeticError(where)
check(k*(1-k)>=32*r/3 and kd*(1-kd)>=64*r/3,"root barriers")
check(3*k+3*k*k/(d-k)<F(1,4),"Rouche contour")
check(48*kd/(d-kd)<62 and F(62,512)<F(1,8),"per-edge seeds and tails")
check((1+F(2,9)*24*kd/(d-kd))**2*3<14**2,"Haar test coefficients")
s8=3*(8*8+29)**3
m=s8+20
# Avoid exponentiating by s8; exponents cancel on dividing both sides by 4^{-s8}.
check(F(62**2,2**42) < F(7,4*64*66**2),"sufficient m")
print("PASS on 0<r<=1/200: 3 roots; Dirichlet event lower bound; finite probe basis.")
print("s8 =",s8,"  m =",m,"  Z=(7/(64*66^2))*4^{-s8}")
