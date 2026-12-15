# Two prescribed directions at a crossing with a local reflection

Let $D_1,D_2$ be bounded planar $C^2$ sound-soft solids with connected exteriors. At a transverse crossing of their walls on the frontier of the unbounded common exterior, suppose the two wall arcs are exchanged locally by reflection $S$ in the bisector of the common exterior sector. Put the crossing at $0$. Assume a smaller open cone about that bisector ray lies in the common exterior all the way to infinity. For convex obstacles this holds automatically, since the two supporting tangents keep the entire open exterior sector clear. The solids need have **no global symmetry**.

Write the angle of the common exterior sector as $\alpha=p\pi/q$ in lowest terms, $0<p<q$. The sector is the one outside both solids. Choosing its supplement instead can change the parity test. An irrational angle in units of $\pi$ already excludes one matching wave by the first nonzero harmonic term. Take the positive bounding rays to have angles $0,\alpha$, so in complex notation $S(z)=e^{i\alpha}\bar z$.

For $k>0$ let $V_+,V_-$ be the real vector spaces of local analytic solutions of $(\Delta+k^2)u=0$ vanishing on both arcs, even and odd respectively under $S$. These spaces depend just on the geometry near the crossing and the frequency.

**Theorem.** If $p$ is even, the two obstacles are distinguished by **every single prescribed incident plane wave** at $k$. If $p$ is odd, suppose the two complete complex far fields agree at two distinct prescribed directions. The following lower bounds are necessary, including when the directions are opposite.

| Position of the two directions | $\dim V_+$ at least | $\dim V_-$ at least |
|---|---:|---:|
| Both on the reflection axis | 4 | 0 |
| Exactly one on the axis | 4 | 2 |
| Neither on the axis, and reflections of each other | 2 | 2 |
| Neither on the axis, in different reflection orbits | 4 | 4 |

Here an orbit is $\{d,Sd\}$, a singleton on the axis. For example, two opposite directions oblique to the axis, neither parallel nor perpendicular to it, require **eight** independent local solutions. In particular $\dim V_+\le3$ and $\dim V_-\le1$ together suffice to distinguish the obstacles at every prescribed pair. There is no size or frequency bound.

**Finite test.** An order $n$ of a nonzero solution must be a positive multiple of $q$. For odd $p$, only odd multiples contribute to $V_+$ and only even multiples to $V_-$. Apply the [polynomial test at a crossing](polynomial-test-at-any-crossing.md). If its first nonidentity polynomial is given by $P_m$, the two dimension bounds from above are the counts of positive multiples of the respective parities satisfying
$$
                         P_m(n(n+m))=0 .
$$
Consequently a failure of either count in the table rules out the two-wave match using just those finite jets. For instance, if the two walls are analytic images of the two lines by the same conformal chart respecting the reflection and the first nonidentity is at $2q$, then the total dimension is at most $q-2$. Two off-axis directions in different reflection orbits suffice whenever $q\le9$ in this case. The [companion construction](prescribing-parities-at-mirror-crossings.md) shows why the parity counts can matter even when the total is exactly four.

## 1. Reflection of the local solutions

Suppose a wave matches. By [continuation at a transverse crossing](../scratchpad2/transverse-crossing-descent.md) the two wall arcs are analytic there under this hypothesis, and the two total fields have one common analytic germ vanishing on both. For analytic wall arcs this also follows by analytic Dirichlet continuation and equality on the exterior sector. Thus if a wall arc is nonanalytic there the matching assumption has already failed.

Every real solution germ vanishing on the two arcs splits into even and odd solutions, by taking its sum and difference with the reflection. Its first homogeneous term is harmonic and a multiple of $r^n\sin(n\theta)$ for $q\mid n$, with $n>0$. Since
$$
              \sin(n(\alpha-\theta))=-(-1)^{pn/q}\sin(n\theta),
$$
the sign of the first term forces the sign of any even or odd solution. The leading space at each order is one-dimensional, so cancellation of equal leading coefficients gives distinct orders in any basis after elimination. This proves the stated root counts. For the example of a nonidentity test at $2q$, the degree bound is $\#\{1\le j<q\}-1=q-2$ since there is no angular error for the two straight rays in the chart.

If $p$ is even, every nonzero germ must be odd after decomposition, since no nonzero even germ is possible. Both quadratures of the matched wave vanish along the bisector. Analyticity on the clear ray gives zero total field out to infinity, impossible for a wave with incident modulus one and a decaying scattered part. This part of the theorem needs just the clear ray.

## 2. Why a local reflection can double the number of required solutions

Shrink the clear cone about the axis so it is invariant under $S$. For each direction on the axis used in the measurements take the even part of its matched field. For each off-axis orbit used, choose one measured representative and take **both** its even and odd parts, using
$$
              \tfrac12(U_d(x)+U_d(Sx)),\qquad
              \tfrac12(U_d(x)-U_d(Sx)).
$$
Each is a complex local solution vanishing on both arcs. On the cone their incident terms are the corresponding combinations of the two plane waves at $d,Sd$. Their remaining terms extend to outgoing fields outside a large disk by the original scattered field and its reflection. This does not require that the reflected obstacle be either of the compared ones. Translation to the crossing is harmless after multiplying each wave by a constant phase.

If both arcs are straight, both spaces already have infinite dimension when $p$ is odd, by the regular polar modes $J_n(kr)\sin(n\theta)$ for all positive multiples $n$ of $q$. Otherwise we prove that **all** real and imaginary parts of the chosen functions are linearly independent. Suppose there is a real relation, written as the real part of a complex linear combination. Denote the complex combination by $Z$. On the cone and then outside a large disk it has the form
$$
                 Z=I+w,\qquad I=\sum_{j=1}^s b_j e^{ik d_j'\cdot x},
$$
where $d_j'$ are the distinct directions in the selected orbits, $s\le4$, and $w$ is outgoing. The relation $\Re Z=0$ holds throughout the cone by analyticity, hence throughout the exterior of the disk. Thus $\Re I$ decays there and vanishes identically by averaging its squared modulus on expanding balls after grouping equal frequencies. The outgoing field $w$ is now purely imaginary, so it is also incoming. Rellich uniqueness gives $w=0$. Hence $Z=I$ on the cone and as a germ at the crossing. This **does not yet say $I=0$** when opposite incident directions occur.

Since $Z$ vanishes on both arcs, its order is at least $q$ unless it vanishes identically. For a sum of $s\le2q-1$ distinct plane waves, this forces all $b_j=0$. Indeed write $d_j'$ as a unit complex number $\zeta_j$ and use
$$
                d_j'\cdot x=(\zeta_j^{-1}z+\zeta_j\bar z)/2 .
$$
Vanishing through degree $q-1$ in the pure powers of $z$ and $\bar z$ gives
$$
              \sum_j b_j \zeta_j^m=0,\qquad -q+1\le m\le q-1 .
$$
Any $s$ consecutive powers form an invertible Vandermonde matrix after column scaling. This covers $q\ge3$ and also $s\le3$.

In the remaining case $q=2$, $s=4$, a nonzero purely imaginary $I$ would need the full support of four directions since three cannot suffice. Its support is invariant under negation by independence of distinct plane waves. It thus consists of two pairs $\pm a,\pm b$ with $a,b$ independent. Write $I/i$ in the real sines and cosines at $a,b$. The vanishing gradient at the crossing eliminates both sines, and the value at zero leaves only a multiple of
$$
           \cos(ka\cdot x)-\cos(kb\cdot x)
       = -2\sin(k(a+b)\cdot x/2)\sin(k(a-b)\cdot x/2).
$$
Locally its zeros are just two lines, contrary to at least one curved germ. Thus $I=0$ in this case as well.

Since the sum and difference columns in each off-axis orbit are independent and different orbits have disjoint incident supports, all coefficients of the original relation vanish.

Each orbit therefore forces two independent real even solutions, and each orbit of size two also forces two independent real odd solutions. This proves the table. The argument works for any number of matched directions as long as the union of their reflection orbits has size at most $2q-1$.

**What worked.** A reflected total field is a valid extra local solution, and its continuation on just one unblocked cone suffices to compare incident terms at infinity. Counting positive and negative powers excludes the residual plane sum even at opposite incidence.

**Where this stops.** Without the reflection, the new functions need not vanish on the same walls. A cone blocked by other components can prevent the comparison at infinity. Satisfying both dimension lower bounds is necessary and does not by itself imply equality of the measured patterns.

[Exact checks](check_reflected_directions.py) include the four positions in the table and the three types of opposite pairs.
