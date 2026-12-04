"""Airy residue margins for the shadow side of the Fock integral."""

from flint import arb, ctx


def main():
    ctx.prec = 192
    first_zero = arb.airy_ai_zero(1)
    second_zero = arb.airy_ai_zero(2)
    first_weight = 1 / first_zero.airy_ai(derivative=1)
    second_weight = -1 / second_zero.airy_ai(derivative=1)
    relative_floor = 1 - second_weight / first_weight
    negative_mass_bound = (-arb.pi() * arb(3).sqrt() / 2).exp()
    margin = 3 * relative_floor / 4 - negative_mass_bound
    assert first_weight > 0 and second_weight > 0
    assert relative_floor > arb(1) / 8
    assert margin > arb(29) / 1000
    print("b1 =", first_weight)
    print("b2 =", second_weight)
    print("(b1-b2)/b1 =", relative_floor)
    print("normalized real-part margin =", margin)


if __name__ == "__main__":
    main()
