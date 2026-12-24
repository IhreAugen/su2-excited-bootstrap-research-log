from fractions import Fraction as F
s=[1,2,3,4,5,6,9]
w=[[1000]*6+[0],[1021,880,1280,664,1210,944,1]]
def m(w,k):return sum(a*b**k for a,b in zip(w,s))
def det(A):
 if len(A)==1:return A[0][0]
 return sum((-1)**j*x*det([[v for l,v in enumerate(row) if l!=j] for row in A[1:]]) for j,x in enumerate(A[0]))
def local(w,d):return [[6*m(w,i+j)-m(w,i+j+1) for j in range(d+1)] for i in range(d+1)]
assert all(m(w[0],k)==m(w[1],k) for k in range(6))
assert F(m(w[1],6)-m(w[0],6),6000*10**6)==F(336,10**8)
for v in w:
 d=[det(local(v,k)) for k in range(4)];assert d[:3]==[15000,350000000,11760000000000]
 print(d)
assert det(local(w[0],3))==435456000000000000
assert det(local(w[1],3))==-1332495360000000000
print('PASS')
