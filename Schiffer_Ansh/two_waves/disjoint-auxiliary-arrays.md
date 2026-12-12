# Fixed central walls cannot be matched by sending the whole array to infinity

Fix $k>0$ and two sound-soft obstacles $K\Subset W$ in $\mathbb R^n$,
$n\ge2$. Assume $C=W\setminus\overline K$ is connected. Put

$$
 h=\dim_{\mathbb R}\{f\in H^1_0(C;\mathbb R):(\Delta+k^2)f=0\}.
$$

The auxiliary obstacle $A$ may have any finite number of components.
It is nonempty and its closure is disjoint from $\overline W$. All
obstacles are bounded $C^2$ solids with connected exteriors. Write
$U_D(d)$ for the total field for the incident wave $\exp(ikd\cdot x)$.
Call $(A,d)$ a match when $K\cup A$ and $W\cup A$ give the same
full complex far field at $d$. The array changes the field if
$U_{K\cup A}(d)$ and $U_K(d)$ differ in the exterior of $K\cup A$.

**Theorem.**

1. In a collection of matches $(A_i,d_i)$ with pairwise disjoint
   array closures, at most $\lfloor h/2\rfloor$ arrays change the
   field. The directions need not be the same.
2. There is a radius $R=R(K,W,k)$ such that **every** matching array
   meets $\overline B_R$. The directions, shapes, sizes, number of
   components, and strengths of the scattered waves are unrestricted.
3. Fix two distinct directions $d_1,d_2$, including possibly
   $d_2=-d_1$. For a sufficiently large radius $R_0=R_0(K,k,d_1,d_2)$,
   among pairwise disjoint closed arrays outside $\overline B_{R_0}$
   at most $\lfloor h/4\rfloor$ can match at both directions. The
   radius can be chosen uniformly for $|d_1-d_2|\ge\delta>0$.

The second assertion rules out even one matching wave among arrays
whose **minimum** distance from the origin tends to infinity while
the two central walls stay fixed. It does not bound the maximum
distance of the outermost component when some of the array stays near
the center.

## 1. Separate the radiation of different arrays

It suffices to treat finite collections. Write $U_{i,s}=U_{K\cup A_i}(d_{i,s})$
for the matching waves of choice $i$, using one or two waves as
appropriate. All four traces in a two-wave comparison, counting real
and imaginary parts, vanish on the two walls of $C$ by the boundary
condition and Rellich's lemma in the exterior of $W\cup A_i$. The same
holds for one wave. Thus the restrictions belong to the complexified
eigenspace of dimension $h$.

Use the decomposition

$$
 U_{i,s}=e^{ikd_{i,s}\cdot x}+w^K_{i,s}+w^A_{i,s}.
 \tag{1}
$$

Here $w^K_{i,s}$ and $w^A_{i,s}$ are the outgoing single layers of
the physical field on $\partial K$ and $\partial A_i$, respectively.
For the convention $-(\Delta+k^2)\Phi_k=\delta$ the density is the
negative exterior normal derivative of the total field, with the
normal pointing out of the solid. Formula (1) follows by extending
the total field by zero in the material, subtracting the incident
wave and applying the outgoing fundamental solution. Each layer
solves Helmholtz away from its own supporting wall.

Suppose there is a real relation on $C$, written as

$$
                   \Re\sum_{i,s}c_{i,s}U_{i,s}=0 .
 \tag{2}
$$

The common exterior of $K$ and the finitely many arrays is connected.
Indeed the solid components have disjoint closures, and a path can
detour around each in a thin connected outer collar disjoint from the
other solids. The connected-exterior hypothesis ensures each solid
component has no enclosed cavity. Thus (2) continues to infinity.
The real part of the incident sum tends to zero. Averaging the finite
exponential sum against its distinct frequencies along a generic ray
shows that this real part is identically zero. The combined scattered
wave is now purely imaginary, hence both outgoing and incoming and
therefore zero.

Fix $i$. It follows that $w_i=\sum_s c_{i,s} w^A_{i,s}$ equals the
negative sum of all remaining scattered layers in the common exterior.
Those remaining layers solve Helmholtz on a neighborhood of
$\overline{A_i}$. The equality in the exterior collar therefore gives
an entire outgoing extension of $w_i$, which must vanish. This argument
does not require the layer density to vanish or the interior frequency
of a component to be nonresonant.

Consequently in the exterior of $K\cup A_i$ we have

$$
       \sum_s c_{i,s} U_{i,s}=\sum_s c_{i,s}U_K(d_{i,s}).
 \tag{3}
$$

Indeed after dropping $w_i$ the left side in (1) extends throughout
the exterior of $K$, has zero trace on $\partial K$ and the specified
incident part. Exterior uniqueness gives (3). In particular the right
side must vanish on $\partial A_i$.

For one chosen wave at each array that changes the field, (3) forces
every coefficient in (2) to be zero. We obtain two independent real
functions per array, proving assertion 1.

**Why one cannot send all components away.** Select a maximal
collection of pairwise disjoint array closures that change the field
at a matching direction, allowing the direction to vary. At most
$\lfloor h/2\rfloor$ selections are possible. Every other such array
closure intersects one of the selected compact sets. A ball containing
these sets with a margin therefore meets every such array.

If the array does not change the field, $U_K(d)$ vanishes on
$\partial A$. This is impossible beyond a fixed ball since the
incident modulus is one and the scattered field of $K$ is uniformly
$O(|x|^{-(n-1)/2})$ over directions. For this uniformity, the incident
Cauchy data on a fixed boundary are continuous in $d$, the exterior
solution operator is continuous, and Green representation on a fixed
enclosing sphere gives the decay bound uniformly on the compact family
of data. The same argument gives the bound for the first spatial
derivatives of the scattered field. Increasing the previous radius
proves assertion 2.

## 2. Two waves cost four real dimensions far from the center

Write $U_K(d_s)=e_s+w_s$, $\delta=|d_1-d_2|>0$ and
$v=(d_1-d_2)/\delta$. Choose $R_0$ enclosing $K$ with

$$
       |\nabla w_s(x)|+k|w_s(x)|<k\delta/3
       \qquad (|x|>R_0,\ s=1,2).
 \tag{4}
$$

No nonzero combination $aU_K(d_1)+bU_K(d_2)$ can vanish on the
whole boundary of a bounded smooth solid beyond this radius. Suppose
it does and normalize $\max(|a|,|b|)=1$. Take a point of maximum
projection of the solid on an axis perpendicular to $v$. At that
point $v$ is tangent to the boundary, so the combination and its
$v$-derivative vanish. For $|a|=1$ apply
$\partial_v-ik(d_2\cdot v)$ there. The second exponential disappears
and the first term has modulus $k\delta$. The remaining terms have
combined modulus less than $2k\delta/3$ by (4), a contradiction.
For $|b|=1$ interchange the indices.

Applying this to (3) forces both coefficients to vanish at each array.
Thus (2) gives no nontrivial relation among the four real fields per
array. This proves assertion 3. The uniform estimates in Section 1
give the asserted uniformity away from coincident directions.

## 3. Arrays selected from an infinite collection of disjoint components

Here is a stronger finiteness conclusion when the components are
chosen from a fixed collection of bounded smooth solids with pairwise
disjoint closures outside $\overline W$. The collection may be
infinite, unbounded and locally accumulating. Each actual array must
be a finite union of its members. **Only finitely many choices of the
array and of a single matching direction are possible**, without any
radius bound. In particular this also holds for simultaneous matches
at two distinct directions.

Choose a complex basis of the span on $C$ of all the matching total
fields, using at most $h$ actual matching choices. If there are none
the conclusion is immediate. For any other choice express its field
on $C$ as a complex linear combination of the basis fields. The
equality extends through the common exterior of $K$ and the finite
union of the components used in that comparison. That exterior is
connected by disjointness. At infinity, comparison of the plane waves
shows that the direction occurs among the basis choices.

Let $\mathcal L$ be the finite set of components used by the basis.
Every component in the new choice outside $\mathcal L$ has zero
outgoing contribution separately. Indeed after canceling the incident
waves, its layer equals a sum of layers regular across the component,
exactly as in the proof of (3). Dropping all such layers extends the
field across all the removed components and gives the physical field
for $K$ together with the retained subset of $\mathcal L$. Thus only
finitely many pairs of direction and far field occur. For each of
these the [one-wave finite-list theorem](../scratchpad/finitely-many.md)
leaves only finitely many obstacles. This proves the claim.

**What worked and what remains.** Separating the scattered waves by
their supports turns a real relation on the fixed region into the
individual identities (3). No bounds on multiple scattering enter.
The radius in assertion 2 is existential. The proof uses the same
eigenspace for all choices and cannot be applied to different central
walls approaching a limit. In particular the [finite observation
construction](two-prescribed-finite-receivers.md) changes the central
walls along with the array. The [diffraction argument](escaping-arrays-and-diffraction.md)
allows moving walls but imposes additional hypotheses on the incoming
fields near the center. Neither proof decides whether a single fixed
array can realize a matching pair of full patterns.
