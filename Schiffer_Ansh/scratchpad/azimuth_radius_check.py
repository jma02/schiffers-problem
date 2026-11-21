"""Check the forward-mode radius formula on a unit sphere at transverse incidence."""
from math import exp, lgamma, log, log1p, sin, cos


def log_odd_factorial(l):
    """Log of (2l-1)!!, including (-1)!!=1."""
    return lgamma(2*l+1) - l*log(2) - lgamma(l+1)


def scaled_regular(l, x):
    term = total = 1.0
    for j in range(1, 80):
        term *= -x*x / (2*j*(2*l+2*j+1))
        total += term
        if abs(term) < 1e-20:
            break
    return total


def estimate(m, k, hard, tail):
    # j_l(x)=x^l s_l/(2l+1)!!; y_l(x)=-(2l-1)!! t_l/x^(l+1).
    # At the orders used here the latter normalization coefficients are positive.
    irregular = [cos(k), cos(k) + k*sin(k)]
    for l in range(1, m+tail+1):
        irregular.append(irregular[-1] - k*k*irregular[-2]/((2*l-1)*(2*l+1)))
    sums = []
    for l in range(m, m+tail+1, 2):
        j0 = scaled_regular(l, k)
        y0 = irregular[l]
        logratio = ((2*l+1)*log(k) - log_odd_factorial(l+1)
                    - log_odd_factorial(l) + log(j0) - log(y0))
        if hard:
            jfactor = l/k - k*scaled_regular(l+1,k)/((2*l+3)*j0)
            yfactor = (2*l+1)*irregular[l+1]/(k*y0) - l/k
            logratio += log(jfactor/yfactor)
        # (l-m)!/(l+m)! times the squared associated Legendre value at zero.
        u, v = (l+m)//2, (l-m)//2
        weight = (lgamma(l-m+1)-lgamma(l+m+1)
                  + 2*(log_odd_factorial(u) - v*log(2) - lgamma(v+1)))
        sums.append(log(2*l+1) - log(k) + weight + logratio - log1p(exp(2*logratio)))
    peak = max(sums)
    log_amplitude = peak + log(sum(exp(term-peak) for term in sums))
    return (2/k)*exp((2*lgamma(m+1) + log_amplitude)/(2*m))


if __name__ == "__main__":
    for m in (10, 30, 80, 160, 320):
        values = [estimate(m, 2.0, hard, 24) for hard in (False, True)]
        for hard, value in enumerate(values):
            assert abs(estimate(m, 2.0, bool(hard), 40) - value) < 1e-10
        print(f"m={m:3d}    soft={values[0]:.9f}    hard={values[1]:.9f}")
    assert all(abs(value-1) < 0.01 for value in values)
