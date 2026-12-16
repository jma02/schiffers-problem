# Surrounding obstacles near the four-dimensional circular example

Take $k=1$ in the plane. Let $a,b$ be the
[order 1 and 20 crossing](two-prescribed-annulus.md).
Use closed solids. We compare

$$
                    K_n\cup A_n,\qquad W_n\cup A_n                \tag{1}
$$

for a **fixed** pair of incident directions. The common material
$A_n$ is disjoint from $W_n$ and contained in a fixed disk $B_R$ with $R>b+1$.
Both configurations are admissible sound-soft obstacles. Suppose

$$
 \overline B_{a-\epsilon_n}\subset K_n\subset\overline B_{a+\epsilon_n},
 \qquad
 \overline B_{b-\epsilon_n}\subset W_n\subset\overline B_{b+\epsilon_n},
 \qquad \epsilon_n\longrightarrow0 .                             \tag{2}
$$

In particular $K_n\subset\operatorname{int} W_n$ eventually. We
impose no convergence of derivatives in (2).

A patch accessible **from the gap** means the following. In a
fixed rectangle in some orthonormal coordinates there is a boundary
graph of $A_n$ converging uniformly with a common Lipschitz bound.
A strip of fixed positive vertical height on one side of this graph
is fluid for the smaller obstacle in (1). The limiting open strip
can be joined to $a<|x|<b$ in a connected open set $G$ all of whose
compact subsets are eventually fluid for that obstacle. Require the
limiting graph arc to lie in $|x|>b$. A patch accessible **from
outside** has the same graph and strip conditions with connection to
$|x|>R+1$ instead. The two patches may be on different components.
Only a subarc of positive length is needed for each condition.

**Theorem.** Assume there is a patch accessible from the gap.

* For any two distinct nonopposite directions, the two full complex
  far fields cannot agree for both directions for infinitely many $n$.
* This also holds for opposite directions if there is a patch
  accessible from outside. More generally it suffices that the two
  outgoing corrections do not both tend to zero locally in the far
  exterior along any subsequence.
* Even one fixed incident direction suffices when the limiting inner
  patch is neither part of a ray from the origin nor part of a
  concentric circle where $Z_1$ or $Z_{20}$ vanishes, with $Z_m$
  as in (3). In particular an off-center circular
  patch suffices.

If instead the gap itself stays connected to $|x|>R+1$ in the
above limiting sense, a single direction suffices without any patch.

For example, suppose the common material lies in $c\le |x|\le d$
for fixed $b<c<d$. It may have arbitrarily many openings of
arbitrarily small widths. If a fixed angular interval of $r=c$
is on the material boundary, the first conclusion applies. If in
addition an interval of $r=d$ is on that boundary, it applies to
opposite directions as well. The intervals may be different.
The two graph limits may also arise from perturbed arcs. The
hypotheses require no path through an opening in the limit.

## 1. How many real fields can be controlled?

Assume equality on a subsequence. Work with the total fields of
the smaller obstacle. They vanish on $\partial W_n$ by Rellich
uniqueness and continuity from the connected exterior of the larger
one. They also vanish on $\partial K_n$. Pass to a further subsequence
with smooth convergence on compact subsets sufficiently far outside
$B_R$ for each incident field. This follows from the
[uniform exterior bound](unrestricted-planar-enclosure.md).


For one prescribed wave take the real and imaginary parts. For two
nonopposite waves take all four real fields. In either case the
limiting real fields are independent far outside, by the distinct
plane frequencies and decay of the corrections. Thus all their
real combinations obey the [uniform doubling estimate](planar-doubling-along-fluid-paths.md).
In particular the coefficients of the combinations need not
stay bounded after normalization in the gap.

For opposite incidences take complex linear combinations giving
the two real incident waves

$$
                     P_1=\cos(d\cdot x),\qquad P_2=\sin(d\cdot x).
$$

Denote their total fields by $F_{1,n},F_{2,n}$. Suppose both
outgoing corrections vanish in the exterior limit. By the complex
version of the doubling estimate and Section 4 of its proof, both
limits then continue as $P_1,P_2$ through the limiting fluid reached
from outside. At any patch accessible from outside they must both
vanish on the limiting graph. But $P_1^2+P_2^2=1$. Hence under
either hypothesis of the second conclusion at least one correction
has nonzero limit.

That limiting correction must have nonzero imaginary part as a
function. Indeed its angular Fourier coefficients about the origin
are multiples of $H_{|m|}^{(1)}(r)$, by passage to the limit on
fixed exterior circles. A real-valued solution would pair opposite
orders by conjugation, forcing all coefficients to vanish by
independence of $H^{(1)}$ and $H^{(2)}$. Take the imaginary part
of the corresponding total field along with the real parts of both
$F_{j,n}$. The exterior limits of these **three** real fields are
independent. The first has zero incident part and nonzero decaying
limit, while the latter two have independent standing incident waves.

Every real combination of these three fields satisfies (1) of
[the doubling proof](planar-doubling-along-fluid-paths.md) uniformly.
Otherwise normalize its three coefficients to a unit vector and pass
to a convergent subsequence. Independence gives a nonzero real
exterior limit, so Sections 1 and 2 of that proof give the required
uniform estimate along the subsequence, a contradiction.

## 2. Keeping the dimension in the gap

Write $l=2,4,3$ respectively for the counts just obtained. On
$\Omega_n=\operatorname{int} W_n\setminus K_n$ the selected fields
are independent by continuation in the connected exterior of the
smaller obstacle and exterior independence for all large $n$.
Replace them by a real orthonormal basis in $L^2(\Omega_n)$.

The new fields extended by zero from $\Omega_n$ have unit $L^2$
norm and unit gradient norm by integration by parts at frequency 1.
They belong to $H^1_0$ of a fixed large disk. Pass to a subsequence
with weak $H^1$ and strong $L^2$ convergence for all $l$ fields.
The limits are orthonormal and vanish off the closed annulus
$a\le r\le b$ by (2). Thus they have zero trace on its two circles
by the Sobolev trace theorem. Tests with compact support in the
open annulus give the Helmholtz equation there. Consequently the
limits are independent members of

$$
 \mathcal E=\operatorname{span}_{\mathbb R}
 \{ Z_1(r)\cos\theta,Z_1(r)\sin\theta,
               Z_{20}(r)\cos(20\theta),Z_{20}(r)\sin(20\theta)\}, \tag{3}
$$

where $Z_m$ are the radial factors vanishing at $a,b$. The description
(3) follows from [the crossing calculation](two-prescribed-annulus.md).

Now return to the original exterior solutions with those same basis
coefficients, without extension by zero. They converge on compact
subsets of the open annulus by interior estimates. The uniform
doubling estimate propagates local bounds throughout $G$. The
only possible limits are the explicit continuations of (3) there,
since $G$ misses the origin. The moving graph argument in Section 4
of [the same proof](planar-doubling-along-fluid-paths.md)
therefore forces all $l$ limiting modes to vanish on the limiting
patch accessible from the gap.

If the limiting connection goes all the way outside, one can use
the two real fields of a single incident wave with their original
normalization. They are locally bounded from outside along this
connection. Their gap $L^2$ norms are bounded too. Indeed if either
norm diverged, dividing by that norm would give a unit limit in
the annulus as above, vanishing on an open disk therein. Hence
the exterior limits are continuations of members of (3), by the
same compactness argument with bounded norms. All such continuations
decay at infinity. This contradicts the incident plane wave.

## 3. Possible common zero arcs

For clarity write $p_m(\theta)=(\cos(m\theta),\sin(m\theta))^T$.
Two independent real members of (3) vanishing on the limit graph
give two-by-two real matrices $A,B$ such that their horizontally
concatenated matrix has rank two and

$$
                 Z_1 A p_1+ Z_{20} B p_{20}=0 .                 \tag{4}
$$

If $A$ or $B$ is zero, the other must be invertible, so the
arc is on one circle of zeros of the corresponding radial factor.
Suppose both matrices are nonzero. The trigonometric polynomial
$\det(Ap_1,Bp_{20})$ cannot vanish identically. Indeed the four
products of one angular factor of order 1 with one of order 20
are independent by the product formulas at orders 19 and 21.
Identical vanishing would force all determinants of one column
of $A$ with one of $B$ to vanish, making the combined rank at most
one. Thus whenever both radial factors are nonzero, (4) restricts
the angle to a fixed finite set. When just one factor vanishes,
the other matrix is nonzero and again only finitely many angles
are possible. The [no third circle theorem](no-third-circle.md)
excludes simultaneous zeros at $r>b$. By connectedness the angle
is constant. This proves the one-wave claim.

For three independent members use the same equation with
three-by-two matrices and combined rank three. The joint kernel
of the three rows in $\mathbb R^4$ is one-dimensional. By the
[no third circle theorem](no-third-circle.md), the vector

$$
                       (Z_1 p_1,Z_{20}p_{20})
$$

is never zero for $r>b$. If it lies in a fixed line throughout a
connected arc, one of the two blocks is everywhere nonzero and
has constant direction up to sign. Hence the angle is constant,
so the arc lies in a ray. Along a ray the two radial functions
are independent on every interval by their different differential
equations. Thus the vector cannot stay in a line. This proves
the three-field claim and implies the four-field claim as well.

[Algebra checks](check_exposed_modes.py) verify the angular product
matrix and the standing-wave changes of basis.

**What worked.** Orthonormalization inside the gap prevents loss
of dimension there. Propagation of bounds only along the paths
needed for each patch permits the interior and exterior to become
disconnected in the limit.

**Where this stops.** The argument leaves configurations whose
surrounding material escapes every bounded set or blocks all access
without a surviving inner graph patch. In the opposite case it also
leaves possible simultaneous invisibility in the exterior limit
when no exterior patch is available.
