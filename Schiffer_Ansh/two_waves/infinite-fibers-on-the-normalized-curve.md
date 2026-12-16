# Infinitely many distinct values on the normalized common zero curve

Assume the hypotheses of the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md). Thus in the plane the true exterior map is regular and univalent on the closed unit exterior and has the form
$$
       f(z)=az+b+\sum_{j=1}^N\frac{c_j}{z-p_j},
 \qquad ac_j\ne0,\qquad 0<|p_j|<1
$$
with distinct poles. We use two prescribed nonparallel directions at the same $k>0$.

Suppose there is a reached real common zero arc off the true rim. Let $S$ be the normalization of the irreducible complex curve through the lifted arc in the product of the two universal covering disks. Denote the coordinate projections on $S$ by $P,Q:S\to\mathbb D$ and the universal cover of $S$ by $\pi:\mathbb D\to S$. Then $\xi=P\circ\pi$ and $\eta=Q\circ\pi$ are the two inner functions of the paired cusp theorem.

**Theorem.** Outside a subset of the first disk of logarithmic capacity zero, fixing $P=w$ leaves infinitely many **distinct values of $Q$** on this very same curve. They leave every compact subset of the second disk, in the sense that only finitely many belong to each compact subset. The statement also holds with $P,Q$ exchanged.

In particular if there is even one open disk of first-coordinate values on which each fiber has finitely many possible second-coordinate values, this arc cannot occur. No uniform bound on their number is needed. The result counts distinct lifted coordinates, without counting repeated visits to a point by the universal cover $\pi$. It does not assert that their images in the physical coordinate plane are all distinct.

A distinct smooth competitor supplies such an arc by the paired cusp theorem. Thus this is an obstruction to a competitor even without any hypothesis of finite branching in its own boundary parametrization.

## 1. A finite fiber would force properness

Write
$$
         g(z,w)=\log\left|\frac{1-\bar w z}{z-w}\right|,\qquad z,w\in\mathbb D.
$$
For any inner function $\xi$ we have, outside a set of $w$ of logarithmic capacity zero, simultaneously for all $z$,
$$
           g(\xi(z),w)=\sum_{\xi(y)=w} g(z,y)                               \tag{1}
$$
with multiplicities. We give the proof to keep track of the exceptional set. For each $z$ move $z$ to zero by a disk automorphism and use Jensen's formula for $(\xi-w)/(1-\bar w\xi)$ on circles in the new variable. For $w\ne \xi(z)$ the nonnegative difference between the two sides of (1) is the limit of the circular means of $g(\xi(\cdot),w)$ as the radius increases to one. In particular the sum is at most the left side without any exception.

Let $\sigma$ be a finite positive measure with compact support in the disk and bounded Green potential $\int g(v,w)\,d\sigma(w)$ for $v$ in the disk. This potential tends uniformly to zero at the boundary. The automorphism in Jensen's formula preserves innerness since it takes radii to nontangential approaches and preserves null sets on the circle. Integrate the means against $\sigma$ and use bounded convergence on the circles. It follows by Fatou that the difference vanishes for $\sigma$-almost every $w$. The single value $\xi(z)$ is negligible since bounded potential excludes atoms.

To see the capacity assertion, a Borel exceptional set carrying a nonzero finite measure of finite logarithmic energy on a compact subset would also carry one of bounded Green potential. Indeed on the compact subset the Green and logarithmic kernels differ by a bounded term. Restrict the measure to a positive-mass compact subset where the original potential is bounded, using finiteness of the energy. The new potential is bounded on that subset by positivity. For any other argument take a closest point of the subset. Its distance to each source is at most twice the original distance. This bounds the new potential everywhere, using also the compact support inside the disk. This contradicts the preceding paragraph. Here and below capacity zero can equivalently be read as absence of such a nonzero measure of finite energy.

Apply the argument for a countable dense collection of $z$ and remove also their countably many images. The sets are Borel by the limit of circular means, and the union still has capacity zero by restriction of measures. For each remaining $w$ the difference is a nonnegative harmonic function of $z$ after removal of matching logarithmic poles. Indeed on a relatively compact disk remove the finitely many nearby terms. The remaining positive harmonic series converges locally uniformly by Harnack's inequality and finiteness at a regular point. Thus equality on the dense set proves (1) everywhere, with the singularities understood by cancellation.

Fix $w$ for which (1) holds. If $P^{-1}(w)$ is finite, write its points as $q_1,\ldots,q_n$, repeated by their multiplicities for $P$. For each $q_j$, every point of $\pi^{-1}(q_j)$ is a preimage of $Q(q_j)$ under $\eta$, with multiplicity at least one. Since $\pi$ is unbranched, group (1) by the points of $S$ and apply the unconditional Jensen inequality for $\eta$ to each group. This gives on $S$
$$
               g(P(p),w)\le\sum_{j=1}^n g(Q(p),Q(q_j)).                    \tag{2}
$$
In particular $n>0$. The normalization map $(P,Q)$ to the bidisk is proper with finite fibers, since the curve is closed there and normalization is locally finite. If $p$ leaves compact subsets of $S$ while $P(p)$ stays in a compact subdisk, then $|Q(p)|\to1$. The right side of (2) tends to zero but the left side is bounded away from zero. This proves that $P$ is proper.

The lifted real arc gives the same property for $Q$. In fact the reflection $u=1/\bar t$ lifts to an antiholomorphic isomorphism $J$ between the two covering disks, chosen to identify the two lifts at a point of the real arc. By uniqueness of lifts it identifies them along that arc. The antiholomorphic involution
$$
                     (z,v)\longmapsto(J^{-1}(v),J(z))
$$
takes the curve to itself, since it fixes the arc and hence preserves its irreducible complex extension. It lifts to the normalization, for example by transporting the local irreducible branches at each point. Thus $Q$ is proper as well.

## 2. Two proper projections give only finitely many branch values

A nonconstant proper holomorphic map onto the disk has finite degree. Indeed fibers are discrete and compact, local multiplicities persist on small neighborhoods, and properness prevents loss of points over a neighborhood. The image is open and closed. Let the degree of $P$ be $n$. Form
$$
      \prod_{P(p)=w}(v-Q(p))
         =\sum_{j=0}^n(-1)^j e_j(w)v^{n-j},\qquad e_0=1 .
$$
Each coefficient is bounded and holomorphic in the disk, by symmetry away from critical values and removability at them. The critical values are locally finite by properness. As $|w|\to1$ all the $Q(p)$ in this product tend uniformly in modulus to one, by properness of $Q$.

Consequently $|e_n(w)|\to1$ uniformly at the boundary. Factoring its finitely many zeros by disk Blaschke factors gives a zero-free function of modulus tending to one. The maximum principle applied also to its reciprocal shows it is a unimodular constant. Write $e_n=B_1/B_2$ with polynomials of degree at most $l$, $B_2$ nonvanishing on the closed disk. On almost every boundary radius the coefficient limits satisfy
$$
                e_j=e_n\overline{e_{n-j}} .
$$
Indeed the symmetric functions of unimodular numbers have this identity, and the error tends uniformly to zero by replacing each $Q(p)$ by its radial projection to the circle near the boundary. Radial limits of the coefficients exist by boundedness. Thus $B_2 e_j=B_1\overline{e_{n-j}}$ on the circle almost everywhere. The right side has no Fourier coefficient above degree $l$, so each $B_2 e_j$ is a polynomial of degree at most $l$.

The discriminant of the resulting monic polynomial in $v$ is therefore rational and not identically zero. To check the latter choose a regular value of $P$ avoiding the first coordinates of the singular points of the curve. These points form a discrete, hence countable, subset, and on the smooth part the normalization is one-to-one. All the roots there are distinct. A branch value of $P$ forces a repeated root by multiplicity. This proves finiteness of the branch values, including the case of degree one where there are none.

## 3. Even one inverse on a tangent disk is impossible

Fix any lift of $t=0$ with tangency point $\omega$ on the first covering circle. No disk internally tangent there can have a holomorphic right inverse to $P$. Indeed write
$$
                      T(z)=\omega(1-\delta+\delta z),\qquad 0<\delta<1,
$$
for a parametrization of that disk. A right inverse gives a map of the disk to $S$, which lifts through $\pi$ to $\psi:\mathbb D\to\mathbb D$ with $\xi\circ\psi=T$. Let $H$ be the height for the chosen lift, a positive constant times the Poisson kernel at $\omega$. On real radii
$$
                         H(T(r))\asymp (1-r)^{-1}.                         \tag{3}
$$
But by the [no-atom theorem](no-atoms-at-the-exterior-poles.md), $H\circ\xi$ is the Poisson integral of a finite measure with no atoms. For such an integral $u$ we have
$$
                  (1-|z|)u(z)\longrightarrow0\qquad (|z|\to1)
$$
uniformly. Along any sequence with direction tending to a boundary point, the scaled kernels are bounded by two and tend to zero away from that point. Use dominated convergence and compactness of the circle. Schwarz–Pick gives $1-|\psi(r)|\ge c(1-r)$, and $|\psi(r)|\to1$ because $T(r)$ tends to the boundary. This contradicts (3).

With only finitely many branch values, take $\delta$ small enough to avoid all of them. Properness would give a covering over this simply connected disk, and hence a right inverse. This excludes the finite fiber in Section 1.

Finally, infinitely many points of $S$ over $w$ give infinitely many distinct second coordinates by finiteness of the normalization fibers. Only finitely many such points can have $Q$ in a compact subset, by properness of the pair and discreteness of the $P$ fiber. Reflection proves the other assertion.

**What worked.** Jensen's formula groups all visits to one normalized point into a single bound. A single finite fiber outside the exceptional set would make both projections proper. Their symmetric functions then force an inverse over a disk reaching one of the forbidden boundary points.

**Where this stops.** Infinite valence on the normalized curve is not excluded by local analyticity. A count of points on the universal disk alone would give no control over returns to the same branch. Even the stronger count above still permits escape through different determinations of the exterior maps.

[Checks](check_normalized_fibers.py) test the Green kernel comparison for repeated sheets, the boundary coefficient identity and the normalization in (3).
