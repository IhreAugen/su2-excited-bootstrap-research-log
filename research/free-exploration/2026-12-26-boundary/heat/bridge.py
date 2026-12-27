"""Rational control of the bridge with no assumption on endpoint scores."""
from fractions import Fraction as Q
from costs import atan, check, exponential_lower, lower, upper, show, C, a

PI_LO = 16*atan(5, 14)-4*atan(239, 7)
d = Q(8, 3)
W = Q(11, 10)


def coth(x):
    return 1 + 2/(exponential_lower(2*x)-1)


def curvature(k, magnetic, cap, one, five, target):
    x = 2*lower(magnetic*k/2)
    K = 2*upper(2*magnetic/k)*coth(x)
    check(x > Q("3.15") and K < cap, "curvature")
    low = lower(PI_LO/(2*cap))*(1-1/exponential_lower(2/cap))/2
    tail = 1/(cap*PI_LO*exponential_lower(cap*PI_LO**2/2))
    check(low > Q(".16") and tail < Q(1, 120000), "Gaussian tail")
    check(1/exponential_lower(1/(2*cap), 8) < one, "first transform")
    check(1/exponential_lower(5/(2*cap), 8) < five, "second transform")
    err = 2*tail/(low-tail)
    check(err < Q(".0002") and (one+five)/2+err < target, "trace")
    print("magnetic", k, show(K), show((one+five)/2+err))


def initial(eta, sigma, tau, magnetic=W):
    # exp(x) <= 1/(1-x). The earlier first row needs a finer Taylor tail.
    e = 1+sigma+sigma**2/(2*(1-sigma/3))
    return 2*(a*magnetic*sigma*tau/3 + 4*eta*sigma*e/(d*tau))


def main0(eta, magnetic, logcap, Jcap, cost_cap):
    A = Q(8, 3)*upper(Q(18, 5)-3*PI_LO/4)
    D = eta*d*magnetic
    check(A < Q("2.975"), "angle")
    check(upper(D)+upper(1+D) < exponential_lower(logcap, 9), "log")
    J = 2*logcap/lower(D)-2/(1+upper(1+D))
    check(J < Jcap and A*eta*magnetic*Jcap < cost_cap, "action")
    print("original main", eta, magnetic, show(J), show(A*eta*magnetic*Jcap))


def start0(eta, sigma, tau, logcap, lengthcap, magnetic, cap):
    check(coth(sigma/4) < exponential_lower(logcap, 40), "log coth")
    check(eta*logcap/lower(a) < lengthcap, "duration")
    cost = initial(eta, sigma, tau, magnetic)
    check(cost < cap, "initial cost")
    print("original start", eta, sigma, show(cost))


def factors(u, eta, gamma):
    """At u=exp(-s/4), return increasing w, B, g^2 from the tangent."""
    z = u**6
    q = Q(3, 10)
    h = 1+C*(1-z)*q
    w = W+gamma*z*C*q*q/h**2
    B = eta*gamma*(1+z*C*q*(1+h)/h**2)
    return w, B, B+eta*w*(C+(d-C)*z)


def envelope(eta, gamma, count):
    # Integrate in v=u^3. Bound increasing numerator on the right,
    # increasing denominator on the left. Round individual terms up.
    total = 0
    x = Q(0)
    _, B, g2 = factors(x, eta, gamma)
    for i in range(1, count+1):
        y = Q(i, count)
        w, next_B, next_g2 = factors(y, eta, gamma)
        phi = upper(1+y**4/(1+y**2))
        total += show((y**3-x**3)*phi*2*w/(lower(B)+lower(g2)), 14)
        x, B, g2 = y, next_B, next_g2
    return Q(8, 3)*eta*Q(total, 10**14)


def duration(eta, gamma, sigma, count=96):
    # u_sigma <= 1/(1+sigma/4). Halve remaining distance to 1 on each block.
    end = 1/(1+sigma/4)
    x = Q(0)
    total = 0
    while x < end:
        step = (min(end, (1+x)/2)-x)/count
        for _ in range(count):
            _, _, g2 = factors(x, eta, gamma)
            y = x+step
            denominator = lower(g2*(1-y**4)*(1-y**6))
            check(denominator > 0, "time denominator")
            total += show(step*y*y/denominator, 14)
            x = y
    return 4*eta*Q(total, 10**14)


def report(eta, gamma, tasks, count=4096):
    price = envelope(eta, gamma, count)
    for T, sigma, tau, cap in tasks:
        ell = duration(eta, gamma, sigma)
        start = initial(eta, sigma, tau)
        print("tangent", eta, T, sigma, tau, show(ell), show(start), show(price),
              show(start+price), "cap", cap)
        check(tau+ell+4 < Q(T, 2), "total duration")
        check(start+price < cap, "total action")


if __name__ == "__main__":
    h = Q(9, 10)
    print("all scaled upper bounds rounded up after multiplication by 10^10")
    curvature(2, Q("2.5"), Q("3.18"), Q(".855"), Q(".456"), Q(".66"))
    curvature(3, Q("1.66"), Q("2.12"), Q(".791"), Q(".308"), Q(".55"))
    main0(h, W, Q("1.263"), Q(".87"), Q("2.563"))
    main0(Q(1), W, Q("1.309"), Q(".86"), Q("2.815"))
    main0(h, Q(2), Q("1.53"), Q(".82"), Q("4.394"))
    start0(h, Q(".07"), Q(1, 2), Q("4.05"), Q("2.99"), W, Q(".445"))
    start0(h, Q(".001"), Q(1), Q("8.3"), Q("6.8"), W, Q(".0042"))
    start0(Q(1), Q(".001"), Q(1), Q("8.3"), Q("6.8"), W, Q(".0042"))
    start0(h, Q(".001"), Q(1), Q("8.3"), Q("6.12"), Q(2), Q(".0051"))
    print("eta T sigma tau: main_time start_price main_price full_price")
    G = 1+1/(4*Q(5, 6)+1)
    check(G == Q(16, 13), "double layer")
    report(h, G, [(15, Q(".0008"), Q(".32"), Q("2.25")),
                  (24, Q(".000001"), Q(1), Q("2.243"))])
    report(Q(1), Q(1), [(15, Q(".0019"), Q(".39"), Q("2.56")),
                       (24, Q(".000001"), Q(1), Q("2.536"))])
