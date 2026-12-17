# Translating the range of pattern differences

Consider **any two distinct** bounded sound-soft solids in $\mathbb R^n$, $n\ge2$, with $C^2$ boundaries and connected exteriors, at one fixed $k>0$. They need not be nested. On the unit sphere $S$ let
$$
 A(\theta,d)=u_1^\infty(\theta,d)-u_2^\infty(\theta,d),\qquad
 \mathcal D=\{d\in S:A(\cdot,d)=0\}.
$$
Let $Y$ be the closed complex linear span in $C(S)$ of $A(\cdot,d)$ as $d$ ranges over **any** nonempty open part of $S$. Thus $Y$ describes approximations by finite sums of experiments. Write $M_t f(\theta)=e^{-ik\theta\cdot t}f(\theta)$. Translating both obstacles by $t$ gives the space $M_tY$ since the extra incident phase for each column is a nonzero scalar. We study these spaces as a necessary test for a match, without assuming they can be computed from two columns.

Let $h$ denote the multiplicity of the Dirichlet eigenvalue $k^2$ on any one nonempty component of $(\mathbb R^n\setminus D_i)\setminus\overline G$, where $G$ is the unbounded common exterior and $D_i$ is either closed obstacle. Take $h=0$ if $k^2$ is not an eigenvalue there.

**Theorem 1 (symmetries).** For a Euclidean isometry $g(x)=Qx+t$ put
$$
                   T_g f(\theta)=e^{-ik\theta\cdot t} f(Q^t\theta).
$$
Suppose $T_g Y\subseteq Y$. Then equality holds and $Q\mathcal D=\mathcal D$. If even a single direction matches, **all such isometries have a common fixed point**. In particular one nonzero translation preserving $Y$ excludes every single-wave match. None of these assertions requires either solid to be symmetric.

If $h=4$ and two distinct incident directions $d_1,d_2$ match, these are the only matching directions. Write $F_j$ for the common pattern at $d_j$. When the directions are nonopposite, $T_gY=Y$ is equivalent to the following two conditions:
$$
          Qd_j=d_{\pi(j)},\qquad
          T_g F_j=e^{-ik d_{\pi(j)}\cdot t}F_{\pi(j)}
                           \quad(j=1,2) .                           \tag{1}
$$
Here $\pi$ is a permutation. At opposition the first condition stays the same, and the second becomes preservation of $\operatorname{span}\{F_1,F_2\}$ by $T_g$. In the plane, an isometry of this type with rotation part of order at least three excludes a two-wave match at $h=4$.

**Theorem 2 (sums of translates).** Put $r=\#\mathcal D\le h$. For all $t$ outside the zero set of a nonzero real analytic function on $\mathbb R^n$,
$$
          Y+M_tY+\cdots+M_{(h-r)t}Y
                  =\{f\in C(S): f(-d)=0\ \text{for all }d\in\mathcal D\}.
                                                                    \tag{2}
$$
Thus the admissible shifts include an open dense set. For $h=r$ take only $Y$. No closure on the sum of the closed spaces is needed.

In the two-direction case $h=4$, there is a sharper deterministic conclusion:
* **Any** $t\ne0$ works in (2), with three spaces.
* $Y+M_tY$ alone works for every $t\ne0$ except possibly a single pair $\{t_*,-t_*\}$.
* In the nonopposite case $Y+M_tY$ always works for nonzero $t$ with $(d_1-d_2)\cdot t\in (2\pi/k)\mathbb Z$.

The conclusion concerns exact linear constraints on the closures of measurements after translations. The coefficients and additional incident directions can be chosen separately for each translated pair.

## 1. Recognizing matching directions and fixing the center

Use the linear pairing of measures and continuous functions, writing $Z$ for the annihilator of $Y$. The [four-condition proof](exact-range-conditions-at-four-modes.md), Section 1, shows $\dim Z\le h$ without requiring any matches. Indeed by reciprocity and analyticity, $\mu\in Z$ gives a matching incident field $\int_S e^{-ik\theta\cdot x}\,d\mu(\theta)$. Its total field on the chosen component lies in the Dirichlet eigenspace, and this map is injective by continuation and uniqueness of the Fourier transform. In particular $Y$ does not depend on which open set was used. Moreover
$$
                    \delta_\theta\in Z\iff -\theta\in\mathcal D
$$
by reciprocity. This proves the bound on $r$. Since $Y$ has finite codimension and $T_g$ is invertible, inclusion implies equality. Common point zeros of the space are carried by $Q$ onto themselves. This proves the assertion about $\mathcal D$.

Suppose $d\in\mathcal D$ and $F$ is the corresponding common pattern. The Green identity (3) of the linked proof shows
$$
        -\gamma^{-1}\delta_d+2ik\bar F\,dS\in Z,                   \tag{3}
$$
with $\gamma$ the nonzero far-field constant there. In particular $F$ is analytic and nonzero as a function, since a plane wave cannot vanish on the obstacle boundary. The transpose of each $T_g$ preserves $Z$. Taking absolutely continuous parts maps $Z$ to a finite-dimensional space of densities in $L^1(S)$, invariant under the transposes on densities, since orthogonal changes and multiplication by a phase preserve singular measures. Applying these maps to $\bar F$ gives
$$
                 e^{-ik\theta\cdot Q^\top t}\bar F(Q\theta).
$$
If translations $t$ in this group were unbounded, take a sequence with $|t|\to\infty$ and convergent orthogonal parts. These functions have constant positive $L^1$ norm but tend weakly against continuous tests to zero. To check this, pass further to a limit of $Q^\top t/|t|$, and rotate this vector to its limit by transformations approaching the identity. The remaining fixed continuous amplitude integrated over level spheres of the limiting linear coordinate gives an $L^1(-1,1)$ density, also in dimension two. Apply the one-dimensional Riemann–Lebesgue lemma. Relative compactness of bounded sets in the finite-dimensional density space gives a contradiction.

The orbit of zero is therefore bounded. The smallest enclosing ball of its closure has a unique center, fixed by the group. Uniqueness follows since the squared distance from a midpoint is the average of the two squared distances minus a quarter of the squared distance between the proposed centers. This proves the fixed point assertion.

At $h=4$, the annihilator is exactly the span of the two masses at $-d_j$ and the two measures (3) for $d_j$, by [Theorem 1 there](exact-range-conditions-at-four-modes.md). The two analytic densities are independent, so no other point masses lie in the span. For nonopposites, the mass at $d_{\pi(j)}$ in $L_{\pi(j)}(T_g f)$ pulls back to the mass at $d_j$ with factor $e^{-ikd_{\pi(j)}\cdot t}$. The density must have the same factor relative to $L_j$, since its coefficients are fixed by these two forward masses. Equivalently, using the unitarity of $T_g$ on $L^2(S)$,
$$
       \int_S\overline{F_{\pi(j)}}T_g f\,dS
           =e^{-ikd_{\pi(j)}\cdot t}\int_S\overline{F_j} f\,dS ,
$$
which is (1). Conversely these identities preserve the four conditions. At opposition the two masses can be removed independently of the two densities, giving precisely the stated span condition. $\square$

## 2. Removing constraints other than the point zeros

For a fixed shift put $m(\theta)=e^{-ik\theta\cdot t}$ and define
$$
               Z_j=\{\mu\in Z:m^i\mu\in Z,\ 0\le i\le j\}.
$$
This is the annihilator of the sum through $M_{jt}Y$. All these sums are closed since they contain the finite-codimensional closed space $Y$. The descending sequence contains the $r$ indicated masses. If $Z_{j+1}=Z_j$ then $mZ_j\subset Z_j$, hence $Z_j$ is stable at every subsequent step. Thus after $h-r$ steps we have the largest $m$-invariant subspace in $Z$.

On such an invariant space, each measure is supported on a finite union of levels of $m$, by applying the characteristic polynomial of multiplication there. We exhibit a shift for which every such measure in $Z$ is supported on a finite set and the levels separate its atoms. Let $\nu$ be the sum of total variations of a basis of $Z$; this dominates all its elements. Its set of atoms is countable. Decompose $\nu$ into a countable collection of restrictions as follows. Start with the atoms and remove them. Next take the affine lines carrying positive remaining mass. Distinct such lines intersect in at most a point, of zero remaining mass, so there are at most countably many. Remove their union. In succession take all affine $j$-planes of positive remaining mass through dimension $n$, removing the union at each step. The same countability follows at each step from null intersections of lower dimension. On each piece of dimension $j\ge1$ every proper affine subspace of its carrying plane is null.

Choose $0<|t|<\pi/k$ outside the countably many proper linear subspaces perpendicular to the direction spaces of these positive-dimensional planes or to differences of distinct atoms. Such choices are dense in this punctured ball by the Baire theorem. The levels of $m$ on the sphere are single linear-coordinate levels since the phase range has length less than $2\pi$. They separate the atoms and are null for all the positive-dimensional pieces. Hence every member of the invariant subspace is a finite sum of point masses. Polynomial interpolation in $m$ separates its individual atoms inside that same subspace. These atoms are exactly among the known $r$ masses. This proves (2) for the selected shift.

To obtain the analytic exceptional set in the theorem, put $d=\dim Z$. For a variable $t$, the map on $Z$ testing the conditions
$$
        \mu\longmapsto\left(\int_S e^{-ikj\theta\cdot t} f(\theta)\,d\mu(\theta)
                      \right)_{f\in Y,\ 1\le j\le h-r}
$$
has rank at most $d-r$. At the chosen shift it has this full rank. Choose $d-r$ individual rows and columns giving a nonzero minor there. Its squared modulus is real analytic on $\mathbb R^n$, by integration of exponentials against finite measures. Where it is nonzero the rank remains full and (2) follows. Use the constant one for the empty minor.

## 3. At most one exceptional pair of shifts

Let $h=4$ with two matches. Put $H=\operatorname{span}\{\bar F_1,\bar F_2\}$. The densities of elements of $Z$ lie in $H$, and their singular parts consist only of the four possible atoms in (1) of the [range theorem](exact-range-conditions-at-four-modes.md). If $t\ne0$ and $\mu,m\mu,m^2\mu\in Z$, the density $u$ of $\mu$ satisfies $u,mu,m^2u\in H$. Some nonzero polynomial of degree at most two in $m$ thus annihilates $u$. Since $m$ is nonconstant on every open set and $u$ is analytic, $u=0$. This leaves just the two point zeros.

For $Y+M_tY$ to fail the asserted equality, there must be some $0\ne u\in H$ with $mu\in H$. In this case $u,mu$ are independent, by the same nonconstancy, so $H=u\operatorname{span}\{1,m\}$. If another nonzero shift $s$ also fails, with $l(\theta)=e^{-ik\theta\cdot s}$, the corresponding density and its product by $l$ in this basis imply
$$
                        l(A+Bm)=C+Dm
$$
with constants and $(A,B)\ne(0,0)$. First cancel $u$ on its nonzero set and then extend by continuity. If $s\ne\pm t$, this is a dependence of four spherical exponentials with distinct source locations $s,s+t,0,t$. Such functions are independent. Indeed use those coefficients on the outgoing point sources at the four locations. A vanishing far field implies the sum is zero outside the sources by Rellich's lemma and continuation since the punctured space is connected. Its singularity at each individual point forces that coefficient to vanish. This contradiction proves the claimed exception bound.

Finally in the nonopposite case the coefficients of the two densities in $\mu$ are determined by its masses at $d_1,d_2$. If $m(d_1)=m(d_2)$, the density in $m\mu$ must therefore equal $m(d_1)u$, so $mu=m(d_1)u$ forces zero density for $t\ne0$. This proves the last assertion. $\square$

**What worked.** A translated measure retains its atomic support, but its density picks up a phase. Repeated multiplication eliminates that density, and at multiplicity four there are just two independent density terms. The single exceptional pair bound uses all observation angles.

**Limits.** Symmetry of the space of differences is an additional hypothesis and need not follow from a match. The two original patterns by themselves do not supply this space. We have not established that any exceptional shift exists. The [checks](check_translation_ranges.py) test the four-functional algebra, a model exceptional shift and the descending dimensions.
