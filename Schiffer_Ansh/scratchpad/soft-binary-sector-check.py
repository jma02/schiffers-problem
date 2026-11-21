"""Check the binary singular-frontier inference on exact local Helmholtz fields.

In three dimensions exp(ikt) Im((x+iy)^q) has 2q equal angular
sectors. Sector numbers refer to their mid-rays. All candidate walls
used here are actual local Dirichlet planes.
"""


def contains(first, sector, degree):
    return (sector - first) % (2 * degree) < degree


def transition(base, target, reached, cycle):
    distance = (target - base) % cycle
    assert 0 < distance < cycle and 2 * distance != cycle
    step = 1 if 2 * distance < cycle else -1
    sector = base
    while sector in reached:
        previous = sector
        sector = (sector + step) % cycle
    return previous, sector


def check(max_degree=48):
    states = tests = sharp = 0
    for degree in range(2, max_degree + 1):
        cycle = 2 * degree
        for width in range(1, degree):
            reached = set(range(width))
            walls = [first for first in range(cycle)
                     if all(contains(first, sector, degree) for sector in reached)]
            assert len(walls) >= 2
            first, second = walls[0], walls[-1]
            e = next(sector for sector in range(cycle)
                     if contains(first, sector, degree) and not contains(second, sector, degree))
            targets = (e, (e + degree) % cycle)
            assert all(sector not in reached for sector in targets)
            marks = [transition(0, target, reached, cycle) for target in targets]
            for wall in walls:
                eligible = [i for i, target in enumerate(targets)
                            if contains(wall, target, degree)]
                assert len(eligible) == 1
                old, new = marks[eligible[0]]
                assert old in reached and new not in reached
                assert contains(wall, old, degree) and contains(wall, new, degree)
                tests += 1
            if width == 1:
                free_to_all = set.intersection(*[
                    {sector for sector in range(cycle) if contains(wall, sector, degree)}
                    for wall in walls])
                assert free_to_all == reached
                sharp += 1
            states += 1
    return states, tests, sharp


if __name__ == "__main__":
    states, tests, sharp = check()
    print(f"{states} reached sectors or sector unions, {tests} tangent assignments")
    print(f"Two marks suffice in all trials; {sharp} single-sector states require a choice.")
