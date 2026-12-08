# A single-wave discrepancy chamber has scaled diameter greater than 7.55

For every nonempty bounded planar open set \(C\), with Dirichlet eigenvalues counted with multiplicity,
\[
 \sqrt{\lambda_3(C)}\,\operatorname{diam}(C)>151/20=7.55 .
\]
In particular a bounded nonzero chamber of a single traveling-wave total field must have \(k\operatorname{diam}(C)>7.55\). Its two real quadratures give independent Dirichlet modes at \(k^2\), and the positive ground state on the connected chamber has strictly lower energy. The same conclusion holds for each connected discrepancy chamber used in the one-wave spectral count. The previous universal diameter threshold was \(7.47\). [Chamber projection for rough walls](312-rough-recovery.md) · [Previous diameter theorem](../diameter-of-a-single-wave-ambiguity-chamber.md)

Thus a measured hidden open region whose connected components all have scaled diameter at most \(7.55\) admits no such chamber, however far apart those components lie. In the finite-list path estimate one may discard each component with \(k\operatorname{diam}\le7.55\) before counting the areas available for chambers. These tests concern the diameter of each component of an enclosure known to contain every charged chamber. They impose no bound on the radius of the true obstacle. An unresolved chamber can still be larger. The punctured first-dipole disk in the previous theorem has a locally admissible zero-free pair and scaled diameter \(2j_{1,1}\simeq7.6634\). [Hidden-region and list consequences](../diameter-of-a-single-wave-ambiguity-chamber.md)

## Six fixed supports and three movable projection intervals

Normalize the diameter to \(D=151/20\), and put \(v_j=(\cos(j\pi/6),\sin(j\pi/6))\). After one rotation and translation the set fits in the regular hexagon \(v_j\cdot x\le D/2\) for the six odd indices \(j\). To see this, choose three successive unit normals \(u_0,u_1,u_2\) separated by \(\pi/3\), and let \(m_i\) be the midpoint of the projection range on \(u_i\). Rotation by \(\pi/3\) reverses the sign of the continuous quantity \(m_0-m_1+m_2\). At a zero the three midpoints are projections of a common center since \(u_0-u_1+u_2=0\). Each projection has width at most \(D\). In particular \(|x|\le D/\sqrt3<5\) in these coordinates. [Universal hexagon and the preceding two-polygon proof](../diameter-of-a-single-wave-ambiguity-chamber.md)

For each of the three opposite pairs of even normals choose an orientation \(e=v_{2j}\) with \(s=\sup_{x\in C}e\cdot x/D\le1/2\). Up to a symmetry of the hexagon the three chosen indices \(j\) are either \((5,0,1)\) or \((2,0,4)\). In the first case reflection can interchange the first and third entries. In the second case the hexagon symmetries realize all permutations of the three entries.

Partition the possible smaller support \(s\) at \(0.46,0.48,0.49,0.50\), allowing every value below the first cutoff. An interval with upper end \(b\) gives \(e\cdot x\le Db\). If it also has finite lower end \(a\), the width inequality gives \((-e)\cdot x\le D(1-a)\). Keeping both constraints yields 60 rationally certifiable outer polygons up to the indicated symmetries. Five of these need a finer split: bisect each of their three support intervals at its midpoint, again identifying congruent cases. All five have finite lower endpoints. Every possible \(C\) remains in at least one resulting polygon.

We use the existing boundary-fitted continuum counting routine at threshold one. Its Crouzeix–Raviart interpolation bound transfers the continuum counting problem to a dyadic matrix, and integer elimination with the accumulated rounding bound gives an upper count including the endpoint. For the normals replace \(\sqrt3\) in \(2v_j\) by \(17320508/10^7\) and add \(10^{-6}\) to the support on that scale. Each affected normal has just one altered coordinate and its error is less than \(10^{-7}\). Thus \(|x|<5\) leaves strict outward clearance. The eigencount applies on the open outer polygon. [Continuum bound and integer elimination](177-fitted-grid.md) · [Counting routine](177-fitted-grid.py)

| Family | Fan subdivisions | Upper count 1 | Upper count 2 | Upper count 3 |
| --- | ---: | ---: | ---: | ---: |
| Initial support intervals | 27 | 39 | 16 | 5 |
| Bisected children of the five remaining cases | 35 | 30 | 0 | 0 |

Every final polygon therefore has \(\lambda_3>1\). Domain monotonicity and dilation give the claimed strict inequality. The finite minimum of these third eigenvalues is still greater than one, so the same proof gives a uniform positive margin beyond \(7.55\), of unspecified size. A separate shorter check with just two support intervals cut at \(0.48\) proves \(\sqrt{\lambda_2(C)}\operatorname{diam}(C)>7.50\). All ten diameter-\(7.50\) enclosures have upper count one.

## Exact replay

Run the following Python from the repository root. It uses only the standard library and the existing integer counting routine.

~~~python
from collections import Counter
from fractions import Fraction as F
from importlib import import_module
from itertools import product
import sys

sys.path.insert(0, "scratchpad/unconditional-round")
count = import_module("177-fitted-grid").polygon_count
q = F(17320508, 10**7)
assert q*q < 3 < (q + F(1, 10**7))**2
normals = ((2,0), (q,1), (1,q), (0,2), (-1,q), (-q,1),
           (-2,0), (-q,-1), (-1,-q), (0,-2), (1,-q), (q,-1))
families = ((5,0,1), (2,0,4))

def canonical(family, labels):
    if family == families[0]:
        return labels <= labels[::-1]
    return labels == tuple(sorted(labels))

def tally(diameter, family, intervals, subdivisions):
    heights = {j: F(1,2) for j in range(1,12,2)}
    for index, (left, right) in zip(family, intervals):
        heights[2*index] = right
        if left is not None:
            heights[(2*index+6) % 12] = 1-left
    rows = [(u, v, 2*diameter*heights[j] + F(1,10**6))
            for j, (u,v) in enumerate(normals) if j in heights]
    return count(rows, subdivisions)[0]

def first_pass(diameter, cuts, subdivisions):
    intervals = list(zip((None, *cuts[:-1]), cuts))
    totals, unresolved = Counter(), []
    for family in families:
        for labels in product(range(len(cuts)), repeat=3):
            if not canonical(family, labels):
                continue
            triple = [intervals[i] for i in labels]
            upper = tally(diameter, family, triple, subdivisions)
            totals[upper] += 1
            if upper > 2:
                unresolved.append((family, labels, triple))
    return totals, unresolved

totals, _ = first_pass(F(15,2), (F(12,25), F(1,2)), 22)
assert totals == {1: 10}
D = F(151,20)
cuts = (F(23,50), F(12,25), F(49,100), F(1,2))
totals, unresolved = first_pass(D, cuts, 27)
assert totals == {1: 39, 2: 16, 3: 5}
refined = Counter()
for family, labels, triple in unresolved:
    halves = []
    for left, right in triple:
        assert left is not None
        mid = (left+right)/2
        halves.append(((left,mid), (mid,right)))
    for bits in product((0,1), repeat=3):
        if canonical(family, tuple(zip(labels,bits))):
            child = [choices[bit] for choices, bit in zip(halves,bits)]
            refined[tally(D, family, child, 35)] += 1
assert refined == {1: 30}
print("Verified the 7.50 second-mode and 7.55 third-mode bounds.")
~~~
