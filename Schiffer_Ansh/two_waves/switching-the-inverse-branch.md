# Switching the inverse branch of a rational gap map

Let $F$ be rational and conformal from $a<|t|<1$ onto a planar
gap $W\setminus\overline K$, taking the inner rim to $\partial K$.
Assume $F$ is regular and injective on a neighborhood of the
closed annulus. Compare $K\cup A$ with $W\cup A$ for the sound-soft
condition, allowing common components $A$ at positive distance
outside $\overline W$. Assume $C^2$ boundaries and connected
exteriors. Let $E$ be the exterior of $K\cup A$, with infinity
adjoined. On the parameter sphere take the component
$$
           \Omega\ \text{of}\ \{|t|>a\}\cap F^{-1}(E)
                         \ \text{containing the gap annulus}.
$$
The map from $\Omega$ onto $E$ is proper, by
[the exterior argument](pole-orbits-of-the-gap-map.md#3-comparing-with-the-physical-wave).
Let $h$ be its degree, equivalently the sum of the orders of the
poles in $\Omega$. Write $P,Q$ for the orders of $F$ at infinity
and zero respectively, allowing zero for a regular value.

Form a closed countable set $S$ on the sphere from zero, infinity
and all the poles of $F$ by adjoining their images under all finite
strings of the two reflections $t\mapsto r^2/\bar t$, $r=a,1$.
It is a finite union of geometric progressions and their limits.

**Theorem.** Assume $h\ge2$. Suppose the following two conditions
hold.

1. All finite critical values of $F$ have just one critical
   preimage each, of local degree two.
2. At one such value there is also a regular preimage outside $S$.

If $P\ne Q$, every single incident plane wave distinguishes these
obstacles. If $P=Q>0$, **any two distinct directions fixed in
advance** distinguish them, including opposite directions.
For odd $P=Q>0$ one direction already suffices. These statements
hold for every $k>0$.

In particular, when infinity is the only pole outside the unit
circle and $2\le P<Q$, the degree hypothesis is automatic.
The theorem places no ray condition on the common exterior
components. An example in Section 4 has no periodically bending
path of the kind in [the earlier path criterion](two-poles-on-a-path-through-the-gap.md).

**Additional conclusion.** Under the same assumptions on $h$ and
the finite critical values, even if $P=Q=0$, single-wave agreement
is impossible if there is **any** finite nonzero pole $z$ passing
the order test
$$
 n(u)+n(r^2/\bar u)<2n(z)
 \quad\left(u\in\{a^{2j}z,a^{2j}/\bar z:j\in\mathbb Z\},
                      \ r=a,1\right),
 \tag{1}
$$
where $n$ denotes pole order with value zero at regular points.
The ordinary Laurent equality exception of the
[pole orbit test](pole-orbits-of-the-gap-map.md) is also allowed.
Here $z$ can be inside the inner circle or in a component
inaccessible from the gap over $E$.

## 1. Changing a second inverse without changing the first germ

Suppose two patterns agree at one direction $d$ and frequency
$k>0$. Use independent physical variables $X=x_1+i x_2$,
$Y=x_1-i x_2$, let $U$ be the total field of $K\cup A$, and set
$$
 F^\#(v)=\overline{F(\bar v)},\qquad
 V(t,v)=U(F(t),F^\#(v)),\qquad p=k^2/4.
$$
Then
$$
 V_{tv}=-pF'(t)(F^\#)'(v)V,\qquad V(t,r^2/t)=0
                              \quad(r=a,1)
 \tag{2}
$$
as germs from the two rims by the boundary condition and Rellich's
lemma. Fix the other coordinate at a gap base for each trace.
The horizontal trace $f(t)$ continues on every path off $S$, and
the vertical trace $g(v)$ on every path off $\bar S$. This is
[the annulus induction](pole-orbits-of-the-gap-map.md#2-why-infinitely-many-reflected-points-cause-no-difficulty),
using only its continuation and loop statements. One can drop
all growth restrictions there. Each loop difference continues
outside a finite set of parameter punctures including the ends.
The estimates on these differences needed below are given
separately in Section 3.

Here is the central observation. Take a large finite physical
point $X_0$ in a regular fiber of the rational map. Exclude from
the physical sphere infinity, the finite critical values, and
$F(S)$. Denote the resulting open set by $B$. We take
$X_0\in B$. Deleting these extra countably many points does not
change the permutation group on a regular fiber obtained by
following inverse branches around loops. Indeed a loop off the
finitely many critical values and infinity can be approximated
in its homotopy class there by a polygonal loop missing the
extra countable set, by small detours or by choosing suitable
intermediate vertices in small disks. To see the latter directly,
the forbidden intermediate vertices for segments from a fixed
point lie in countably many lines. The same construction works
for connecting paths on the parameter sphere.

Let $N$ be the degree of the rational map on the whole sphere.
The inverse permutations form the full symmetric group on $N$
letters. Before the extra deletions the covering is connected,
so its group is transitive. Loops around the finite critical
values generate the permutations, since their product in a
suitable order accounts for a loop about infinity. Each such
generator is a transposition by assumption 1. For clarity,
a collection of transpositions generates all permutations on
each connected component of the graph of the transposed pairs,
by conjugating along paths. Transitivity makes the graph
connected.

Choose two different preimages $t_0,t_1$ of $X_0$ in $\Omega$.
The subgroup of physical loops that fix $t_0$ on return acts
by all permutations of the other $N-1$ preimages. These loops
are exactly the projections of loops based at $t_0$ in
$F^{-1}(B)$. Among these parameter loops, take the ones contractible
in the larger domain $\widehat{\mathbb C}\setminus S$. They
form a normal subgroup at the level of homotopy classes, being
the kernel of the map induced by inclusion. Their permutations
therefore form a normal subgroup of the symmetric group on the
remaining letters.

By assumption 2 choose a regular preimage $t_*$ outside $S$ of
a finite critical value with a unique simple branch point.
In a sufficiently small disk about $t_*$ the map is one-to-one
and the disk misses $S$. Take a small circle about that value
missing the deleted set on the circle and lift it inside the
disk. Choose the radius to avoid the countably many forbidden
distances, enclosing no other critical value. Join this lifted
circle to $t_0$ in $F^{-1}(B)$ and return by the reverse joining
path. The joining path exists since the deleted preimages are
countable and closed. The parameter loop is contractible off $S$,
while its projection transposes two other inverses. Conjugation
gives all transpositions on the remaining letters. In particular
we can send $t_1$ to **any** other member of the fiber different
from $t_0$ by such a loop.

## 2. Carrying the physical plane term to every pole

Use $Y_b$ for the fixed vertical coordinate and set
$\eta=ik(d_1-i d_2)/2$, $\sigma=ik(d_1+i d_2)/2$.
Initially the two local inverse branches through $t_0,t_1$ give
germs of the horizontal trace, as functions of $X$, which differ
by an entire function of $X$ of growth
$O(\exp(C\sqrt{1+|X|}))$. Indeed reach both through $\Omega$
avoiding poles and $S$. Their physical paths stay over the
exterior, where a difference of the Green kernel determinations
is a compact boundary integral of the entire Bessel series.
See [Section 3 of the rational gap proof](rational-maps-of-the-gap.md#3-continuing-the-two-traces-through-successive-annuli).
In particular their incident terms are identical.

Now continue both germs along the same projected loop of
Section 1. Both inverse paths miss $S$, so these continuations
exist by (2) and the annulus induction. Their difference continues
as the same entire function. The first germ returns unchanged
by the monodromy theorem applied to its contractible parameter
loop, since $f$ admits continuation along every path off $S$.
Consequently we have obtained a determination over the new
inverse point representing the original physical germ up to
that entire difference.

Choose an outgoing physical ray from large modulus avoiding the
deleted values, with $X_0$ on it. For each pole choose a local
inverse over the ray tending to that pole. We have just supplied
the required determination at its start, using the first
determination directly if that inverse starts at $t_0$.
On the terminal path it is
$$
                  e^{\eta X+\sigma Y_b}
                        +O(\exp(C\sqrt{|X|})).
 \tag{3}
$$
This holds through every bounded interval of lifted angles near
the pole. To see the assertion even when the deleted points
accumulate at the end, compose the physical germ available on
the full lifted exterior with the local meromorphic map, retaining
the entire difference. This explicitly continues the determination
through the omitted parameter points on the tail. Use the local
inverse in a root of the reciprocal for the lifted charts.
The ray may be chosen in any open angular interval because
the deleted physical set is countable.

The same reasoning for $F^\#$ in the vertical variable applies
since reflection by complex conjugation preserves the two
covering hypotheses. It supplies a determination with vertical
plane term $e^{\eta X_b+\sigma Y}$ at **every** pole of $F^\#$.
We have used just the one measured incidence. The two determinations
need not occur on a simultaneous physical access.

In particular at any finite nonzero pole passing (1) the
subexponential bound on every determination in
[Sections 1 and 2 of the pole orbit proof](pole-orbits-of-the-gap-map.md)
contradicts (3) along a ray with $\Re(\eta X)>c|X|$, $c>0$.
Those local estimates and the annulus induction use only the
order test on the orbit. Its location on the physical exterior
was used there solely to get (3). This proves the additional
conclusion.

## 3. The comparison at the ends

First suppose $P,Q>0$ and $P\ne Q$. Put $D=\max(P,Q)$ and
$L=\min(P,Q)$. Compare the horizontal parameter end with order
$D$ to the vertical end of order $L$ under either diagonal in
(2). In fact one can finish using just that diagonal and the
loop estimates coming from the two rims.

All loop differences at those ends are subexponential in $R^D$,
where $R$ is modulus on a tail to infinity and reciprocal
modulus on a tail to zero. This follows by the
[loop induction at the ends](pole-orbits-of-the-gap-map.md#4-rational-maps-with-a-pole-at-infinity)
applied to these two ends. A fixed change costs a polynomial
times $\exp(C R^{D/2})$ at most. A diagonal passage costs a
polynomial times $\exp(C R^{(D+L)/2})$ by the variation estimate
[(4) in the rational gap proof](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another).
Both exponents are strictly less than $D$. The original Green
loop differences are also subexponential on this scale. Thus
the auxiliary differences with finitely many punctures retain
the bound through both operations and on the lifted terminal
charts. This argument is symmetric in the two ends.

By Section 2 the vertical end with order $L$ has one determination
of growth $\exp(O(R^L))$, and hence every determination reached
by a compact path to a terminal ray is subexponential in $R^D$.
Indeed compare the two accesses by a loop before continuing
along the ray. Its difference is auxiliary with finitely many
punctures and the indicated bound on every terminal determination.
Use rays avoiding the countable deleted sets, making bounded
turns when comparing the local lifts. Cauchy estimates on slightly
larger sectors give the same subexponential estimate for variations
with polynomial losses.

Now take the horizontal determination at the end of order $D$
given by (3) on a ray where $\Re(\eta X)>c|X|$.
Use the wall access and continue both arguments as in (2) along
that chosen horizontal path, retracing its initial wall access
before following the desired path. Its vertical partner is a
determination of the kind just estimated. Moving fixed coordinates
along the compact histories to the wall and back is permitted
by the rectangle formula. The diagonal estimate in reverse
therefore makes the horizontal trace subexponential in $R^D$.
Since $|X|\asymp R^D$ this contradicts (3).

If just one order is positive use the same loop bounds with
$D>0,L=0$. The regular end can lack an independently supplied
small determination, so use both diagonal comparisons. Let
$v$ be the vertical parameter tending to the regular end and
take the **same** vertical access in both comparisons, by
retracing each vertical wall access first. In the horizontal
variable the two arguments are $r^2/v$ for $r=a,1$. By (3)
and the loop estimates their traces at the original fixed
coordinate each have the plane term plus a subexponential
remainder in $R^D$. The two leading horizontal coordinates
are $b r^{2D} R^D$ times a common phase for a pole at infinity,
or $b r^{-2D} R^D$ times a common phase for a pole at zero,
where $b$ is the corresponding nonzero Laurent coefficient.
Choose the direction of $v$ so the real parts after multiplication
by $\eta$ have positive distinct leading constants $c_1<c_2$.
Pass from the slower trace to the common vertical one and back
to the faster trace. The lengths of the physical paths to radius
$R$ are $O(R^D)$ and $O(1)$, respectively. Variation up to that
radius of the slower trace costs at most
$\exp((c_1+o(1))R^D)$ by its expansion and Cauchy estimates.
The two diagonal passages and compact fixed changes cost at
most $\exp(o(R^D))$. This contradicts the growth with constant
$c_2$ at the endpoint. This is the two-rate comparison of
[the rational gap proof](rational-maps-of-the-gap.md) in either
orientation.

Finally for $P=Q>0$ use
[the signed direction argument](opposite-waves-and-isolated-products.md).
In Section 2 there the access hypothesis at infinity is used to
identify the horizontal class modulo the subspace $M_0$ containing loop
differences with that of the incident plane. The determination
(3) gives precisely this comparison, since its error represents
the zero class. The loop induction, the two comparisons with a
common vertical access, and the isolation of the signed direction
are unchanged. Thus at most one signed direction can match,
and none can match for odd order.

## 4. An example with no periodic access

Let $a=1/2$ and take
$$
 F(t)=t+10^{-4}\left(t^2+t^{-3}+(t-1/8)^{-1}\right).
 \tag{4}
$$
On $0.49\le |t|,|u|\le1.01$ the divided difference of the
perturbation is bounded by
$$
 10^{-4}\left(2.02+3/0.49^4+1/(0.49-1/8)^2\right)<0.007 .
$$
This gives a univalent collar and the homotopy turning on the
perturbation preserves nesting. Here $P=2,Q=3$ and infinity
is the only exterior pole, so $h=2$ regardless of $A$.

To check assumption 1 write $F=N_1/N_2$ in reduced form and
let $H$ be the reduced numerator of $F'$. It has degree seven.
The polynomial
$$
               \operatorname{Res}_t(H,N_1-yN_2)
$$
has degree seven in $y$ and is square-free, as verified by
[the exact check](check_inverse_branch_switch.py). Equivalently
one may check degree seven and coprimality with its derivative
modulo seven using the integer representatives in the script.
The product formula for the resultant then gives seven simple
critical points with distinct finite values. On $(1/8,\infty)$
the function tends to positive infinity at both ends. At the
positive minimum value there is a further preimage on the negative
real axis by the limits at $-\infty$ and $0^-$. It is regular
by assumption 1 and lies outside $S$, whose finite nonzero
members are positive real numbers. This gives assumption 2.

One can choose the common material to obstruct every access
$t(s)=a e^{s+i\theta(s)}$ with $\theta$ real and
$2\log(1/a)$-periodic. Take $R$ large and put $M=10^{-4}R^2$.
Uniformly in the angle $\alpha$, both
$$
    F(R e^{i\alpha})/M,\qquad F(4R e^{i\alpha})/(16M)
$$
are within $0.01$ of $e^{2i\alpha}$. Put one smooth common
component in $0.9M<|X|<1.1M$ containing the closed region
$$
          0.98M\le |X|\le1.02M,\qquad \Re X\le M/2 ,
$$
and a second in the same scaled annulus at $16M$ containing
$$
          0.98(16M)\le |X|\le1.02(16M),\qquad \Re X\ge-8M .
$$
Use annular sectors with rounded corners leaving openings about
the positive and negative real rays, respectively. For example
before rounding one may use radial bounds $0.95,1.05$ times
the corresponding radius and remove an angular interval of
half-width $\pi/4$ about the indicated ray. The required compact
regions lie strictly inside the sectors. The components are
disjoint smooth Jordan solids outside $\overline W$, and the
exteriors remain connected.

A path avoiding the first component at radius $R$ must have
$\cos(2\alpha)>0.49$, while avoidance of the second at radius
$4R$ requires $\cos(2\alpha)<-0.49$. The two angles are the
same by periodicity. Thus the path criterion does not apply,
while the theorem excludes equality for **every** single wave.

**What worked.** Two initial inverse values over the physical
exterior allow one value to change while the trace on the other
returns unchanged. The Green kernel difference is entire, so
the plane term is retained even at an inaccessible pole.

**Where this stops.** The switching argument needs at least
two initial inverse values and sufficient permutations fixing
one of them. The two critical-value assumptions are sufficient
for the permutation step. The argument does not treat all
rational maps, or arbitrary smooth obstacles.
