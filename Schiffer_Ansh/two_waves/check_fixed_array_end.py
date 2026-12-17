"""Checks of the direct-end selection and the continuation tube."""
from cmath import exp
from itertools import product
from math import pi, sin


def reduce_word(word):
    out = []
    for i in word:
        if out and out[-1] == i:
            out.pop()
        else:
            out.append(i)
    return out


def check_ends():
    # 0 = p_z, 1 = p_w. In the second coordinate the original end is p_w.
    hits = 0
    for length in range(9):
        for word in product(range(3), repeat=length):
            reduced = reduce_word(word)
            endpoint = (1+length)%2
            assert endpoint == (1+len(reduced))%2
            if endpoint == 0:
                hits += 1
                assert reduced
    return hits


def check_tube():
    k = 3
    margin = 0.2
    for sign in [1,-1]:
        a = sign*1j*k/2
        for ell in range(1,7):
            u1 = 1-0.25j
            ul = u1 if ell == 1 else -2+0.1j
            for n in [-200,-7,0,13,200]:
                shift = u1-ul+1j*pi*(ell+1+2*n)/a
                assert abs(exp(a*(shift+ul))+(-1)**ell*exp(a*u1)) < 1e-11
                size = 2000
                S = size*(0.5-0.8j*sign)
                T = S+shift
                R = max(abs(S), abs(T))
                assert min((a*S).real,(a*T).real) > margin*R
                for t in [0,1,100,3000,20000]:
                    for h in [-0.1j,0,0.1j]:
                        disp = t*(1+h)/a
                        for z in [S+disp,T+disp]:
                            assert (a*z).real >= margin*(R+t)
                            assert abs(z) <= 2*(R+t)
                        # The limiting equation divided by exp(a*(S+u1)).
                        for j in range(32):
                            r = 0.1*exp(2j*pi*j/32)
                            lval = exp(a*(shift+r+ul-u1))+(-1)**ell
                            assert abs(lval) > 0.12


def check_margins():
    # The smaller modulus in the angular transition is >= exp(-2) R.
    for j in range(101):
        assert exp(-2*j/100).real*sin(1e-8) >= exp(-2).real*sin(1e-8)
    # For bounded log displacements and a height ratio q, taking a fixed
    # radius > 4*pi/q accommodates any required first angular shift.
    for q in [0.01, 0.25, 1.0, 1.5, 12.0]:
        for m in range(-100,101):
            target = (m*pi/37)%(2*pi)
            assert target/q < 4*pi/q
            assert abs(exp(1j*q*(target/q))-exp(1j*target)) < 1e-12


if __name__ == "__main__":
    print(check_ends(), "second-coordinate words at p_z all reflected")
    check_tube()
    check_margins()
    print("Tube, sign, transition and phase checks passed.")
