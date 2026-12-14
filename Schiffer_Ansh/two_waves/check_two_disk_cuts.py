"""Checks for one-wave-two-disks.md using only exact integer and rational arithmetic.

The finite chain tests the iteration of a barrier estimate, not the existence
of the continuous Green function. No directions or obstacles are sampled.
"""
from fractions import Fraction as Q


def chain(retention):
    # Solve u_0=1, u_l=u_{l-1}, 2 u_i=q_i(u_{i-1}+u_{i+1}) backwards.
    # q_i is the prescribed factor at internal seam i.
    rev = [Q(1), Q(1)]
    for q in reversed(retention):
        rev.append(2*rev[-1]/q - rev[-2])
    return [x/rev[-1] for x in reversed(rev)]


def verify_return():
    examples = 0
    for h in range(2, 28):
        length = h*h
        for pattern in (1, 2, 3):
            retention = [1-Q(1+i % pattern, h+3) for i in range(length-1)]
            values = chain(retention)
            assert values[0] == 1 and values[-1] == values[-2]
            bound = Q(1)
            for i, q in enumerate(retention, 1):
                assert 2*values[i] == q*(values[i-1]+values[i+1])
                assert 0 < values[i] <= q*values[i-1]
                bound *= q
                assert values[i] <= bound
            # e^(-x) <= (1+x)^(-1) for x>=0. Verify the weaker
            # purely rational bound also for the nonuniform examples.
            assert values[-1] <= bound <= (1-Q(1,h+3))**(length-1)
            assert bound <= 1/(1+Q(length-1,h+3))
            examples += 1
    return examples


def verify_scales():
    # Strict inequalities used when H_s=H_{s-1}**8.
    for s in range(3, 12):
        # Exponent of H_1 in sqrt(H_1) H_{s-1}^(-1/4).
        exponent = Q(1,2)-Q(8**(s-2),4)
        assert exponent < 0
    # A lower comparison for alpha given 1 <= alpha*(H_prev+H*alpha),
    # after normalizing constants. Also test the refined exceptional mass.
    for r in range(2, 151):
        H = r**8
        trial = Q(1, 2*r**4)
        assert trial*(r+H*trial) < 1
        assert H*trial > r
        assert 1/(H*trial) == Q(2,r**4)
        # O(H^-2) omitted mass and O(log(H)) terms are lower order.
        assert Q(1, H**2) < trial
    for B in range(1, 251):
        tau = Q(1, 8*B)
        j = 64*B
        assert 2*tau*B < 1 and tau*j > 7
        assert (1-2*j) < -2
        # Choose an integer exponent for M^b to dominate U^-5 even
        # when H^3 <= U^(tau/2).
        assert (96*B)*(tau/2) > 5


if __name__ == "__main__":
    cases = verify_return()
    verify_scales()
    print(cases, "exact finite-chain boundary problems verified.")
    print("149 effective-height comparisons and 250 exponent choices verified.")
