# A numerical area obstruction for any two prescribed sound-soft waves

Let $d_1\ne d_2$ be fixed before measuring either column, possibly
$d_2=-d_1$, and $k>0$. Let $D_i\subset\mathbb R^n$ be two
distinct bounded nonempty $C^2$ open solids with connected exteriors
$E_i$. Allow disconnected material. Assume their full complex sound-soft
far-field patterns agree for both directions.

Let $G$ be the unbounded component of $E_1\cap E_2$. In the plane
**each nonempty connected component $C$ of either
$E_i\setminus\overline G$ satisfies**
$$
                 |C|>(3+3\cdot10^{-10})\pi j_{0,1}^2/k^2,
                 \tag{1}
$$
where $j_{0,1}$ is the first positive zero of $J_0$.
The same applies if $G$ is enlarged by every bounded component on
which both columns agree as physical fields. In particular, if a
connected joint exterior and the known geometry give an upper bound
at or below the right side for every connected discrepancy, the two
prescribed waves suffice. No assumption on diameter or number of holes
enters (1). For nested solids the total difference in area must exceed
the displayed threshold.

The improvement over the project's prior planar multiplicity argument
is an explicit positive constant in the area gap above three ground-state
disks. The proof replaces a compactness step by elementary estimates.
The numerical gain is small. The underlying geometric statement is that
all three nodal domains cannot remain near disks as the location of a
forced singular point moves through the chamber.

## Experiment 1. Count the physical fields, including opposite waves

For a component $C$ as above, restrict the two total fields of $D_i$
to $C$. A boundary point in $E_i$ must belong to the other solid's
boundary, since a joint-fluid neighborhood meeting the matched open
set lies in that set. Approach from the matched side to obtain zero
values. The remaining boundary points lie on the native wall. Thus
the two complex fields give continuous Dirichlet eigenfunctions at
$k^2$. On irregular open sets the zero trace in $H^1_0$ follows
by truncating each real component $v$ to
$(v-t)_+-(-v-t)_+$, of compact support, then letting $t\downarrow0$.
At least one component exists, by an open material difference.

All four real fields are independent in any dimension $n\ge2$.
A relation $\Re\sum c_j U_j=0$ continues to $E_i$. Its real
incident sum tends to zero at infinity, so all its Fourier coefficients
vanish by averaging on a ray separating the distinct frequencies
among $\pm kd_j$. The scattered sum is now purely imaginary and
outgoing, hence also incoming and identically zero by Rellich's lemma.
For nonopposite directions the Fourier argument already gives
$c_1=c_2=0$. For opposites the remaining standing incident sum
would vanish on the whole solid boundary. It is constant along every
line perpendicular to $d_1$, so it vanishes throughout the bounded
solid by following these lines to the boundary. This again gives
$c_1=c_2=0$.

**What worked and what stopped.** This recovers the earlier rank-four
argument for all directions. The rank of the real and imaginary parts
in the chamber differs from the radiation rank of their far fields
after reflection and conjugation. Having four independent modes alone
does not prevent resonance. In $n\ge3$ even a second Dirichlet level
can have high multiplicity. In the plane we exploit dependence of
the nodal sets on the chosen member of the four-dimensional space.

## Experiment 2. Obtain an explicit nearly circular level curve

Scale spatial coordinates by $k/j_{0,1}$, so the eigenvalue becomes
$a^2=j_{0,1}^2<6$. In this experiment and the next, areas in estimates
are divided by $\pi$ unless the factor is displayed. Set
$$
          \tau=5\cdot10^{-5},\qquad \delta=3\cdot10^{-10}.
$$
Let $V$ be a nodal domain of a nonzero real mode, and suppose
$|V|\le (1+\delta)\pi$. Its positive normalized restriction $w$,
with sign reversed if necessary, is in $H^1_0(V)$ by truncation,
has $\|w\|_2=1$ and energy $a^2$. Write
$A(t)=|\{w>t\}|$ in ordinary area and $P(t)$ for the perimeter.
The Faber--Krahn inequality gives $A(0)\ge\pi$. Choose $t_0>0$
with $A(t_0)=\pi(1-\tau)$, using analyticity in $V$.
Faber--Krahn applied to $(w-t_0)_+$ gives
$$
       1-t_0\sqrt{\pi(1+\delta)}
        \le \|(w-t_0)_+\|_2\le\sqrt{1-\tau},
       \qquad t_0\ge\frac{\tau}{2\sqrt{\pi(1+\delta)}} .
$$

There exists a regular $t\in(0,t_0)$ with $P(t)\le2\pi(1+\tau)$.
Indeed, by coarea and Cauchy--Schwarz the energy dominates the
integral of $P(t)^2/(-A'(t))$ over the range of positive heights.
Replacing $P(t)^2$ by $4\pi A(t)$ gives exactly the energy of
the circular decreasing rearrangement, at least $a^2/(1+\delta)$.
These formulas apply since the positive levels are interior and compact,
the critical set has area zero by analyticity, and almost every height
is regular. Equivalently one obtains the rearranged energy by writing
the new radius as $\sqrt{A(t)/\pi}$ and changing variables. On compact
subintervals of the positive height range, $A$ is absolutely continuous
by coarea and its derivative is strictly negative almost everywhere,
so its inverse is absolutely continuous there as well.

If all regular levels below $t_0$ violated the claimed upper bound,
the excess over the rearranged energy would satisfy
$$
 \frac{a^2\delta}{1+\delta}\ \ge\
 \frac{4\pi^2\big((1+\tau)^2-(1+\delta)\big)t_0^2}
      {\pi(\tau+\delta)}
 \ \ge\
 \frac{(2\tau+\tau^2-\delta)\tau^2}{(1+\delta)(\tau+\delta)} .
$$
Here $\int_0^{t_0}(-A')\le\pi(\tau+\delta)$.
The rightmost expression exceeds $4.9\cdot10^{-9}$, while the
left side is less than $1.8\cdot10^{-9}$.

At the selected level one connected component $H$ of $\{w>t\}$
has area at least $\pi(1-4\tau)$. Indeed the square roots of
the component areas divided by $\pi$ sum to at most $1+\tau$
by isoperimetry, so the largest area divided by $\pi$ is at least
$(1-\tau)^2/(1+\tau)^2$. Let $J$ be the interior bounded by the
outer Jordan curve of $H$, filling in any holes. Its area divided by
$\pi$ lies between $1-4\tau$ and $(1+\tau)^2<1+3\tau$.
Its boundary is contained in $V$.

There is a center $z$ such that
$$
                   B_{.974}(z)\subset J\subset B_{1.026}(z).
                   \tag{2}
$$
Indeed, parametrize the positively oriented outer curve at constant
speed on $[0,2\pi]$, as a complex Fourier series
$\sum_{m\in\mathbb Z} b_m e^{im\theta}$.
Parseval and Green's formula give
$$
 \sum m^2|b_m|^2\le (1+\tau)^2,\qquad
 \sum m|b_m|^2=|J|/\pi\ge1-4\tau .
$$
Put $h=6\tau+\tau^2$. Since
$\sum_{m\ne0,1}1/(m^2-m)=2$,
the uniform error from $b_0+b_1e^{i\theta}$ is at most
$\sqrt{2h}$. Also
$1-4\tau-h\le |b_1|^2\le (1+\tau)^2$, since
$|m|\le m^2-m$ for $m\ne0,1$. Winding about points in the
inner disk proves (2) with $z=b_0$.

**What worked and what stopped.** Control of the outer level curve
gives a large filled disk and a bound on missing area, even when small
holes remain inside that curve. Treating the whole inner disk as a
subset of the original nodal domain would be unjustified.

## Experiment 3. Move a singular zero into the first disk

Suppose $|C|\le(3+\delta)\pi$ in the scaled variables. At any
$p\in C$ we can impose $f(p)=0$, $\nabla f(p)=0$ on the
four independent real fields and retain a nonzero real mode $f$.
At least three distinct nodal domains approach $p$. Indeed the
first nonzero Taylor polynomial is homogeneous harmonic of degree
at least two. Four rays with alternating signs therefore emanate
from $p$. If the two positive rays belong to the same nodal
domain, join them by a simple arc in that domain. Trim it at the
rays to make a Jordan curve with their initial segments through
$p$. The two negative rays are then separated near $p$ and
cannot be joined in their sign domain. If the positive rays are
already in different domains there is nothing to prove.

Every nodal domain costs at least $\pi$ by Faber--Krahn.
Consequently there are exactly three, all approaching $p$, and each
has area at most $(1+\delta)\pi$. Apply (2) to all three.
The filled Jordan interiors $J_i$ are pairwise disjoint. Their
curves are disjoint and nesting would put two disjoint components
$H_i,H_j$ of areas at least $(1-4\tau)\pi$ each in a single
filled region of area at most $(1+3\tau)\pi$. Also $p\notin J_i$
for any $i$. Otherwise another nodal domain, approaching $p$
but disjoint from the curve of $J_i$, lies wholly inside $J_i$.
This gives the same area contradiction.

For one initial choice of mode, let $c$ be the center in (2)
for its first region $J$. Since $H\subset C$,
$$
              |B_{.974}(c)\setminus C|\le7\tau\pi .
$$
Choose $p\in C\cap B_{.1}(c)$ and repeat the construction at this
new $p$. Denote the new centers by $z_1,z_2,z_3$. They have
mutual distances at least $1.948$ by disjointness. Since the
new $H_i$ lie in $C$, we have
$$
 \left|B_{.974}(c)\setminus\bigcup_i B_{1.026}(z_i)\right|
            \le(19\tau+\delta)\pi < .032^2\pi .
            \tag{3}
$$
Indeed the missing part in $C$ is bounded by
$|C|-\sum_i|H_i|\le(12\tau+\delta)\pi$.

The disks $B_{1.07}(z_i)$ must cover $B_{.30}(c)$, since any
uncovered point would center a disk of radius .032 violating (3).
Moreover, two of these enlarged disks cannot intersect within
$B_{.30}(c)$. Suppose $x$ is such an intersection. Choose
orthonormal coordinates with the two centers at $(\pm s,0)$, so
$.974\le s<1.07$. Then $|x_1|\le .096$ and
$|x_2|\le\sqrt{1.07^2-.974^2}<.48$. Take $y=(0,\pm .48)$
on the same side as $x$. We have
$$
 |y-x|<.49,\qquad |y-z_i|\ge\sqrt{.974^2+.48^2}>1.08
$$
for the two centers in question. The third center has distance
at least $\sqrt{1.948^2-1.07^2}$ from the midpoint by averaging
the squared distances to the first two. Its distance from $y$
therefore exceeds $1.14$. Thus $B_{.032}(y)$ also violates (3).

By connectedness $B_{.30}(c)$ now lies in just one enlarged disk.
Hence $|c-z_i|\le .77$ for one $i$, and
$|p-z_i|<.87<.974$ puts $p$ inside $J_i$, a contradiction.
Undoing the scaling proves (1).

**What worked and what stopped.** This is an explicit gap for every
planar connected chamber carrying four independent real Dirichlet
eigenfunctions continuous and zero on its boundary. It uses the freedom
to locate a singular zero twice, rather than a stability theorem for
a multiply connected membrane. The planar separation of alternating
sign arcs does not persist in higher dimensions, and even a strong
area bound leaves arbitrarily large discrepancies untreated. The
argument does not prove identification by two prescribed directions
at unrestricted size.

## Extension to higher multiplicity

Suppose a planar chamber supports $h\ge4$ independent continuous
real modes at the same energy, zero on the boundary. Set
$$
 q=\lfloor h/2\rfloor,\quad L=q+1,\quad
 \tau=\frac{.00095}{4L+7},\quad \delta=.12\,\tau^2.
$$
Then $|C|>(L+\delta)\pi j_{0,1}^2/k^2$.
In particular $m$ distinct incident directions on mutually distinct
unoriented axes give $h=2m$ by the Fourier argument. The same holds
if the list includes exactly one antipodal pair.

Indeed, at any point the regular polar expansion has one coefficient
at angular order zero and two at every higher order. Setting orders
below $q$ to zero costs $2q-1<h$ real conditions. If the actual
vanishing order is $b\ge q$, the $2b$ alternating sign sectors
visit at least $b+1$ different domains. To see this, join small
marks in the sectors belonging to each single domain by a finite
embedded tree in it. Draw radial spokes from the zero to those marks,
stopping each at the first hit of its tree. Contract each tree.
The resulting plane graph consists of one central vertex joined to
the sign-domain vertices by $2b$ spokes alternating in sign.
It is bipartite and no face has length two, since parallel edges
bounding such a face would be consecutive and of the same sign.
A single edge traversed twice cannot give a length-two face at the
central vertex of degree $2b$. Euler's formula yields the claim.

If $|C|\le (L+\delta)\pi$ after scaling, there are exactly $L$
domains and all approach the chosen point. Experiment 2 applies with
the new constants, since the excess energy lower bound exceeds
$1.9\tau^2$ and its upper bound is at most $.72\tau^2$.
Estimate (2) is unchanged as $\tau\le5\cdot10^{-5}$. In (3) the
missing area bound becomes $((4L+7)\tau+\delta)\pi<.032^2\pi$.
The estimate for the third center applies to every other center.
The contradiction is unchanged.

**What worked and what stopped.** The local argument only sees two
nearby disks at a time, so no regularity or combinatorial bound on
the other nodal domains is needed. With several antipodal pairs the
actual real rank must be checked separately.
