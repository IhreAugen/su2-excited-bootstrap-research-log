"""Frequency-by-frequency covariance comparison. Exact scalar inequalities."""
from verify import check,Q,up

mu=Q(3,2)
c=Q(347,1000)
v=3*(Q(455,1000)-Q(818,10000))
nmax=Q(291,200)



def stieltjes(n,b,mu,c):
    check(n>0 and b>c*mu,'support')
    return (n-(mu-c*n)**2/(b-c*mu))/c


def budget(count,theta,mu=mu,c=c,v=v,nmax=nmax):
    B=2*(mu*mu+v)
    # b = second moment of the denominator channel; its norm-square is n.
    lo=mu*mu/nmax
    check(lo>c*mu and mu>nmax*c,'increasing in n')
    worst=Q()
    for i in range(count):
        a=lo+(B-lo)*i/count
        b=lo+(B-lo)*(i+1)/count
        worst=max(worst,stieltjes(nmax,b,mu,c)*(B-a)**2)
    r=min(Q(1,4),mu**3/worst)
    check(r*(1+theta)>1-theta,'frequency comparison')
    print('cells',count,'worst numerator <=',up(worst),
          'ratio >=',-up(-r),'angle <=',up((1-r)/(1+r)))


if __name__=='__main__':
    print('scalar response <=',up(stieltjes(1,mu*mu+v,mu,c)/2))
    budget(2048,Q(439,500))
    budget(16384,Q(877,1000))
    # Spin >= 1, or several nontrivial factors. Divide the energy variable by mu.
    for k,n,theta in [(6,'1.447','.823'),(8,'1.397','.775'),(15,'1.301','.661')]:
        d=4*v/(3*k)
        check((Q(n)-1)**2*(1+d)>=d,'overlap')
        print('total degree Casimir >=',k)
        budget(8192,Q(theta),Q(1),Q(1,6),d,Q(n))
