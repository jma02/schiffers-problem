"""Lower-bound the true cubic's Dirichlet counting function at k=16."""

from flint import arb, ctx


def main():
    ctx.prec = 100
    # The five-guard geometry test encloses the radial minimum above 1.6.
    # The disk's argument at its wall is therefore k * 1.6 = 25.6.
    arguments = [arb(j) / 10 for j in range(1, 257)]
    counts = []
    for order in range(21):
        values = [argument.bessel_j(order) for argument in arguments]
        assert all(value > 0 or value < 0 for value in values)
        count = sum(
            (a > 0) != (b > 0) for a, b in zip(values, values[1:])
        )
        counts.append(count)
    lower_bound = counts[0] + 2 * sum(counts[1:])
    assert lower_bound == 152
    print(counts)
    print("Interior Dirichlet eigenvalues strictly below 256 >=", lower_bound)


if __name__ == "__main__":
    main()
