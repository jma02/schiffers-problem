"""Check the finite arithmetic around the explicit unrestricted frequency gain."""

from fractions import Fraction

from flint import arb, ctx

from atlas_endpoint_check import root_box


def affine_dominates(lhs, rhs):
    """Test lhs(q) >= rhs(q) for all integers q >= 1."""
    intercept, slope = lhs
    rhs_intercept, rhs_slope = rhs
    return slope >= rhs_slope and intercept+slope >= rhs_intercept+rhs_slope


def main():
    ctx.prec = 128
    t = root_box("7.0155866", "7.0155867", 1)
    a = root_box("3.8317059","3.8317060",1)/t
    assert 1/(4*(t+arb("0.00000001"))) > arb("0.035")
    inner_radius, strip = arb("0.015"), arb("0.002")
    assert (4+2*arb.pi())*inner_radius*strip < arb.pi()*inner_radius**2
    assert 2*a > 1 and a < arb("0.55")
    assert (arb("0.00025")/3)**2-32*arb("1e-12")-arb("1e-35") > arb("6e-9")
    assert (arb("1e-9")-arb("1e-10"))/16 > arb("5e-11")
    assert arb(2).log()/arb("4e14").log() > arb("0.02")
    assert 8+Fraction(-200,9) < -10
    assert 8+Fraction(-35,2) < -9
    assert 8-35 < -10
    # Decimal exponents for E, eta_old and Delta_edge are affine in q.
    e_exponent = (1100000,1000)
    old_exponent = (50+2*e_exponent[0],2*e_exponent[1])
    excess_exponent = (600+18*e_exponent[0],18*e_exponent[1])
    edge_rounding = (20000000,20000)
    assert affine_dominates(edge_rounding,old_exponent)
    assert affine_dominates(edge_rounding,excess_exponent)
    flux_exponent = (e_exponent[0]//10-1600, e_exponent[1]//10)
    # After interpolation, allow a factor 10^802 and an extra factor 10
    # within the observed conormal before raising to the power 1/50.
    observed = (Fraction(flux_exponent[0]-1,50)-802,Fraction(flux_exponent[1],50))
    assert affine_dominates(observed,(1,1))
    # D >= 10^(-2p-46), r >= 10^(-2p-48), H >= 10^(-6p-146).
    # The non-exponential terms in the logarithm of the inverse excess
    # budget are bounded by 2(2(6p+146)+3(2p+50)+6).
    assert affine_dominates((1000,1000),(2*(2*146+3*50+6),2*(2*6+3*2)))
    # If N <= 10^(2p+49), the required digit count
    # 2(p+4)2^N+1000(p+1) is less than 10^(10^(2p+50)).
    # 2p+50 < 4p+100 proves that A(p) dominates this for every p>=1.
    assert affine_dominates((100,4),(51,2))
    # The proof uses a spanning path on four cells. B(A(p)) gives enough
    # previous-cell digits for the seed A(p) required by its successor.
    n_cells = 4
    n_edges = n_cells-1
    assert n_edges == 3 and n_cells*Fraction(1,10)**2 < 1
    assert 2*t+1 < 16
    print("Checked seed, observation margins, power budgets, and four-cell composition.")
    print("p0=1; p_(i+1)=B(A(p_i)) three times; M=A(p3).")
    print("Energy excess <=10^-M, near-disk frequency gain 10^(-M-3).")


if __name__ == "__main__":
    main()
