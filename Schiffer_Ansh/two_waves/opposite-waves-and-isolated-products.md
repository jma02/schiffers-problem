# Opposite waves and distinct products of leading coefficients

Keep the planar sound-soft configuration and the notation of
[the direction test](directions-from-separated-poles.md).
Thus $F$ maps $a<|t|<1$ onto the gap between $K$ and $W$, is
holomorphic and injective on a neighborhood of its closure,
and maps the inner circle to $\partial K$. We compare $K\cup A$
and $W\cup A$, with common obstacle components $A$ allowed at
positive distance outside $\overline W$, $C^2$ boundaries and
connected exteriors. A direction matches if the two complex
far fields agree in every observation direction at the given
$k>0$.

**Theorem 1.** Let $F$ be rational with poles of the same order
$D>0$ at zero and infinity. Suppose infinity can be reached from
the gap with the image staying in the exterior of $K\cup A$ up
to the endpoint. The orders and locations of other poles are
unrestricted. Then **at most one incident direction matches**.
In particular any two distinct directions chosen in advance
distinguish these obstacles, including opposite directions.
If $D$ is odd, every single direction distinguishes them.

Consequently the reachability assumption can be dropped when
all finite nonzero poles are simple. In fact some exterior pole
is reachable by [properness](pole-orbits-of-the-gap-map.md#3-comparing-with-the-physical-wave),
and a reachable finite exterior pole in this case already excludes
a single match by the simple pole test there.

**Theorem 2.** In the finite pole setting of
[Theorem 1 of the direction test](directions-from-separated-poles.md)
take a reachable exterior pole $P$ of order $D$. As there, suppose
each tested pair of orders sums to less than $2D$ or equals
$(D,D)$. Assume the products $b_j c_l$ for the $(D,D)$ pairs
are pairwise distinct. Then opposite directions always distinguish
the obstacles. More precisely, each product can account for at
most one of the two possible signs of a matching direction.
If $D$ is odd, no direction matches.

We prove both claims. In either case a match requires a nonzero
square-root term with a specified phase at one of the continued
zero curves. The two directions $d$ and $-d$ would require
incompatible phases at the same curve.

## 1. Trace classes on a line

Write $p=k^2/4$ and $\eta=ik(d_1-i d_2)/2$ for the components
of one real unit direction $d$. Use vertices indexed by integers,
with even vertex $2j$ horizontal and odd vertex $2l+1$ vertical.
Edge $i$ joins $i$ to $i+1$. On a common lifted exterior chart
with variable $T$ use the following physical coordinates at
the vertices.

* In Theorem 2 put $T=w^{-D}$ and take
  $B_j=F(a^{2j}P e^w)$, $C_l=F^\#(a^{-2l}e^{-w}/P)$, where
  $F^\#(v)=\overline{F(\bar v)}$. At vertices of order $D$ the
  leading terms are $b_j T,c_l T$.
* In Theorem 1 put $T=t^D$ at infinity and take
  $B_j=F(a^{2j}t)$, $C_l=F^\#(a^{-2l}/t)$.
  Write $F(t)\sim b t^D$, $F^\#(1/t)\sim c t^D$, and put
  $\rho=a^{2D}$. Here $b_j=b\rho^j$, $c_l=c\rho^l$.

For each edge joining two vertices of order $D$ define
$$
                 S_i=\{\xi:\xi^2=-p b_j c_l\}
 \tag{1}
$$
using its horizontal and vertical indices. For all other edges
put $S_i=\varnothing$. The nonempty sets in (1) are disjoint
in both theorems. In Theorem 1 they are the pairs of roots of
$-pbc\rho^i$. They can lie on a single line in the transform plane.

Use classes of traces of exponential type in $T$, modulo traces
subexponential in $T$ on every bounded interval of unwrapped
arguments. For a finite set $S\subset\mathbb C^*$ write
$\mathcal P(S)$ for the following property of a trace $f$.
Its transform
$$
                  \int e^{-sT} f'(T)\,dT
 \tag{2}
$$
uses a compact access and a terminal ray opposite to $\arg s$
at large modulus. It continues on the sectors of the log cover
between consecutive rays of $S$, with holomorphic germs from
the larger-argument side at all nonzero points of those rays
outside $S$. For empty $S$ require continuation on the entire
log cover. This is a class property. In fact $\mathcal P(\varnothing)$
is equivalent to the zero class, by ray rotation and
[the inverse transform estimate](two-reflected-pairs-at-one-pole.md#3-recovering-the-other-trace).

Two rules will be useful.
Adding points to $S$ preserves $\mathcal P(S)$. Also
$$
 \mathcal P(S)\ \text{and}\ \mathcal P(S')
                   \quad\Longrightarrow\quad\mathcal P(S\cap S').
 \tag{3}
$$
Subdivide by all the rays of both sets. Continuations coincide
inside each sector from their common germ near infinity. At
every point outside the intersection on a dividing ray at least
one continuation supplies the germ from above in argument.
On a ray with no point of the intersection, these germs fit
together down the entire ray. They agree with the other side
first near infinity and then by the identity theorem on
overlapping disks down the ray. This permits removal of that
ray. In particular different radii on the same ray cause no
problem.

At each edge use the linear relation of
[Section 1 of the reflected pair proof](one-exceptional-reflected-pair.md#1-what-is-preserved-when-a-path-crosses-the-cut-twice).
A pair of classes belongs to it if they are the two characteristic
traces of a solution of the mixed equation with zero diagonal
on the corresponding lifts. In its two variables $s,t$ the
equation is
$$
 Z_{st}=-p B_j'(s) C_l'(t)Z,\qquad Z(s,s)=0.
 \tag{4}
$$
Normalize the classes to fixed coordinate zero by the transport
operator (4) in that reference. This is only a normalization by
integration on a chart. Both projections are onto. These facts
hold with the present quotient because the variation bounds
of the diagonal and rectangle formulas have at most exponential
cost in $T$, and the compact changes of fixed coordinate have
subexponential cost. Indeed the order at each vertex is $<2D$
and the sum on an edge is $\le2D$. A compact history applied
to a constant source contributes a zero class. In particular
a class can be read by transporting from any fixed coordinate,
and the plane solution normalizes to $e^{\eta X}$ horizontally.

For any pair of classes in the relation the following implication
holds in **either** direction,
$$
       \mathcal P(S)\ \text{at one end}
          \quad\Longrightarrow\quad \mathcal P(S\cup S_i)
                                 \ \text{at the other}.
 \tag{5}
$$
For $(D,D)$ this is the
[fractional moment calculation](two-reflected-pairs-at-one-pole.md)
in coordinates divided by their leading coefficients.
[Sections 1 and 2 of the direction test](directions-from-separated-poles.md)
justify the change to $T$, fixed-coordinate transport and the
other edges. They apply to exponential type on every bounded
interval of lifted arguments.

At vertex $v$ let $L_v$ be all classes obtained from zero at
a vertex strictly to its left by a finite sequence of relations
moving right. Define $R_v$ by reversing left and right. These
are subspaces since one can pad a shorter path by zero pairs.
Set $M_v=L_v+R_v$. By (5) the two subspaces have the property
for finite subsets of $\bigcup_{i<v}S_i$ and
$\bigcup_{i\ge v}S_i$, respectively. By (3) their intersection
is zero.

**Transport of $M_v$.** If a pair belongs to the relation on
edge $v$, one entry belongs to its $M$ if and only if the other
entry does. Indeed for an input in $L_v$ every output belongs
to $L_{v+1}$. An input in $R_v$ has some output in $R_{v+1}$
by removing the last step of its defining path, including the
case of a zero input at the previous vertex. Two outputs for
the same input differ by an output with zero input, in $L_{v+1}$.
Add the two parts and use the same reasoning in reverse.
Consequently each relation induces a bijection modulo $M$.
Simultaneous shifts of both lifts preserve (4) and all these
subspaces. In Theorem 1 relabeling $i\mapsto i+2j$ is exactly
the coordinate scaling $T\mapsto\rho^j T$ in the formulas for
the functions at the vertices. Thus the spaces at repeated
copies of an end agree under this scaling.

## 2. Reaching zero from the plane trace

Let $e_{2j}$ denote the class of $e^{\eta B_j}$ at a horizontal
vertex of order $D$. It has $\mathcal P(\{\eta b_j\})$ by the
coordinate change in the direction test. It is nonzero since
$\eta b_j\ne0$, by taking a ray of strict growth. We show that
a matching wave forces
$$
                             e_0\in M_0.
 \tag{6}
$$

For Theorem 2 apply the [pole orbit induction](pole-orbits-of-the-gap-map.md#2-why-infinitely-many-reflected-points-cause-no-difficulty)
with membership in $M_v$ at the corresponding vertex. This uses
precisely the invariance under the two operations described
in [the reflected pair proof](one-exceptional-reflected-pair.md#2-the-physical-trace-at-the-cut).
The initial collar and the entire terms of square-root growth
from loops represent zero. The membership is linear, independent
of the transported fixed coordinate and preserved in both
directions by (4). Thus compact changes of history and switches
of annuli preserve it. At the reachable pole the physical trace
is the plane plus an error of square-root exponential growth
in the physical coordinate. Its normalized class is $e_0$,
which proves (6).

In Theorem 1 the ends are outside every finite annulus of that
induction. It only gives the assertion for **loop differences**,
as in [Section 3 of the direction test](directions-from-separated-poles.md#3-the-two-ends-of-equal-order).
In this application impose $M$ at the horizontal parameter
infinity and vertical parameter zero, with no conditions at
the reverse ends. The scaling observation at the end of Section 1
makes both rim operations preserve these conditions. The same
induction applies since the initial differences are zero classes
at the tested ends and further differences are linear combinations
and transports by those operations. Rationality gives only
finitely many parameter punctures for each such auxiliary
difference. Hence comparison with the physical access to
infinity identifies any reached horizontal trace there with
$e_0$ modulo $M_0$.

Use the common vertical access of that same section. The two
diagonals have the same vertical trace after fixed-coordinate
normalization and their horizontal traces are the physical ones
modulo $M$ at vertices 0 and 2. Thus $e_0$ corresponds to $e_2$
by the two successive bijections modulo $M$. Scaling and reversing
when needed give
$$
  e_0+M_0 \longleftrightarrow e_{2n}+M_{2n}
                  \qquad (n\in\mathbb Z).
 \tag{7}
$$
Here the intermediate vertical trace is of exponential type
through bounded turns by the diagonal estimate applied
to either horizontal determination. The common vertical germ
persists on the lifted chart by continuation.

By [the end direction test](directions-from-separated-poles.md)
there is an integer $m$ with $\eta b\in S_m$. Thus
$\eta b_n\in S_{m+2n}$. First let $m\ge0$ and choose $2n>m$.
Start at $e_{2n}$ and use surjectivity to obtain a sequence of
actual related classes back to a class $z_0$ at zero. By (7),
$z_0-e_0\in M_0$. By (5), $z_0-e_0$ has the property with
a finite set contained in $\bigcup_{i\ge0} S_i$, since only
edges $0,\ldots,2n-1$ and the two plane rates occur. Its left
part therefore vanishes by (3), after subtracting its right
part. So $z_0-e_0\in R_0$.

Represent that difference by a path from zero on the right,
padding with zeros so it extends at least to vertex $2n$.
Subtract its portion on $[0,2n]$ from the first sequence of
classes. This is allowed by linearity of the relations.
We now have a path from $e_0$ to a class at $2n$ in
$e_{2n}+R_{2n}$. From the left, its possible points belong to
$S_m\cup\bigcup_{0\le i<2n} S_i$. From the right they belong
to $\bigcup_{i\ge2n} S_i$, using only finitely many at a time.
The sets are disjoint, so the terminal class is zero by (3).
This proves (6). For $m<0$ use $2n\le m$ to the left.
The difference $z_0-e_0$ is now in $L_0$ since all its points
have indices $<0$. The final class belongs to $e_{2n}+L_{2n}$
with indices $<2n$ since $m+2n<2n$, while the path from $e_0$
uses only indices $\ge2n$. Again the terminal class is zero.

## 3. Finding the edge that loses the plane rate

Write $\xi_0=\eta b_0$. For either theorem, (6) and (3) require
that $\xi_0$ belong to one of the sets (1). There is exactly one
such edge, say $m$. Indeed individual elements of the two
subspaces defining $M_0$ involve only finitely many points by
(5). Since $e_0$ has only the point $\xi_0$, the part of its
decomposition coming from the side without $m$ is zero by
subtraction and (3). Hence we have a finite path from $e_0$
to zero, moving toward and across $m$. It must cross $m$ since
the path read from zero otherwise gives an exceptional set
disjoint from $\{\xi_0\}$.

At each vertex of this path apply (5) starting from $e_0$ and
also from the zero end. The two edge lists used are disjoint.
By (3) the class has $\mathcal P(\{\xi_0\})$ up to the loss of
the rate at edge $m$, and is zero after that crossing. Before
the crossing no class is zero, since otherwise (5) back to
$e_0$ would give a set missing $\xi_0$. In particular at $m$
one trace is nonzero with the single allowed point $\xi_0$
and the other is subexponential. The single allowed **sign**
here is essential.

## 4. A sign from the zero curve

At edge $m$ write $X=B_j$, $Y=C_l$. Use the physical coordinates
$$
              x=-\xi_0 X/b_j,\qquad y=-\xi_0 Y/c_l.
$$
Then $U_{xy}=U$ by (1), and $x,y\sim-\xi_0 T$ on the
continued zero curve. By the coordinate rule for (2), one
trace has $\mathcal P(\{-1\})$ and is not subexponential, and
the other is subexponential. These assertions persist under
changing the fixed coordinates by compact histories.
At poles of order $D$ the lifted physical charts used here exist
by inversion in the $D$th root of the reciprocal.

Take a large base on the curve with $y$ positive, translate
both coordinates to this base and retain their names. Then
$f(x)=U(x,0)$ and $h(y)=U(0,y)$ both vanish at zero.
They and their derivatives are subexponential in a narrow sector
of the positive ray. Indeed the possible exceptional point $-1$
is in the opposite direction, so the inverse transform proof
after (2) applies separately on rays with $|\arg x|<\pi/4$ or
$|\arg y|<\pi/4$. In the rotated transform coordinates the right
half-plane misses the point and its negative-direction cut.
One uses the component of the continued transform containing
that half-plane, which exists since $\mathcal P(\{-1\})$
gives the whole sector between the two bounding negative rays.
The sector maximum principle gives the uniform bound on smaller
sectors, then Cauchy's estimate applies to the derivatives.

On the curve put
$$
 R=2\sqrt{xy},\qquad q=\tfrac12\log(x/y),
 \qquad R\sim-2\xi_0 T,\qquad q\to0 .
$$
There is a convergent expansion for $q$ in $R^{-1/D}$ by
inversion, and one can take $R$ real and positive tending to
infinity. Near $t=1$ put
$$
 M(t)=\int_0^\infty e^{-tv} h'(v)\,dv+
             \int_0^\infty e^{-v/t} f'(v)\,dv .
 \tag{8}
$$
This germ is nonzero. Otherwise the transform of the nonzero
class would agree near $1$, after inversion of the argument
if needed, with minus the transform of the zero class. The
latter continues on the entire log cover of $\mathbb C^*$.
The former agrees with its starting germ at large positive
radius by continuation along that ray. Continuing around any
bounded interval at sufficiently large radius then gives
$\mathcal P(\varnothing)$, a contradiction.

We recall the relevant Gaussian computation from
[Section 3 for algebraic exterior levels](all-algebraic-exterior-levels.md#3-the-outer-curve-cannot-have-fractional-powers).
Here both terms are ordinary trace integrals and the plane
term of that computation is absent. The zero value gives,
for sufficiently small $\theta_0>0$,
$$
 \sqrt{\frac R{2\pi}}\int_{-\theta_0}^{\theta_0}
    e^{-R(1-\cos\theta)}M(e^{q+i\theta})\,d\theta=O(e^{-c_*R})
 \tag{9}
$$
for some $c_*>0$. Indeed use the rectangle formula with
$J(z)=\sum z^r/(r!)^2$ and
$$
 J(xy)=\frac{1}{2\pi i}\oint e^{ty+x/t}\frac{dt}{t}
$$
on $t=e^{q+i\theta}$. The exponent before the trace correction
is $R\cos\theta$. Extend the central trace integrals along
the rays through the endpoints $x,y$ to infinity. At a real
multiple $u\ge1$ of the respective endpoint the real part
subtracted is $uR\cos\theta/2$, which dominates the subexponential
cost on the two narrow sectors. Rotation back to positive rays
gives (8). For the other angles and $0\le u\le1$ the normalized
real exponent divided by $R$ is
$(1-u/2)\cos\theta-1+o(1)$, uniformly strictly negative.
The translations can be taken sufficiently far out that all
straight paths in these sectors stay on the physical charts.

Let $J_*$ be the order of the zero of $M(e^q)$ at $q=0$, including
zero for a nonvanishing value. With $z=R^{-1/2}$ the Gaussian
expansion of (9) in $q,z$ has lowest homogeneous term a nonzero
constant times
$$
 \sum_{r=0}^{\lfloor J_*/2\rfloor}
 \frac{J_*!(-1/2)^r}{r!(J_*-2r)!}q^{J_*-2r} z^{2r}.
 \tag{10}
$$
Indeed use $v=2\sin(\theta/2)$ and expand the analytic amplitude
in $q,v$ against the Gaussian. All powers of $z$ from integration
are even. The expansion holds to every fixed order with the
Taylor remainder estimated by the corresponding absolute
Gaussian moments. At $z=1$ the polynomial is the monic Hermite
polynomial, whose roots are real and simple by orthogonality
for the Gaussian weight. The exponential error in (9) forces
every coefficient after substitution of the convergent series
for $q$ to vanish. Thus $J_*>0$, $q/z$ stays bounded and tends
to one of those simple roots. At the zero root the formal
equation determines $q/z$ recursively in integral powers of $z$
by simplicity, also among fractional series. Since (9) has
only even powers of $z$ before substituting $q$, uniqueness
with $q/z\to0$ implies that $q$ is even in $z$ in this case.
Thus either $q$ is an ordinary convergent series in $1/R$ or
$$
                    q=\beta R^{-1/2}+O(R^{-1}),
                  \qquad \beta\in\mathbb R\setminus\{0\}.
 \tag{11}
$$

The ordinary possibility would give $x=y+\delta(1/y)$ with
$\delta$ holomorphic at zero. The
[ordinary Laurent transfer](rational-maps-of-the-gap.md#2-passing-a-simple-pole-in-both-coordinates)
takes a subexponential trace to a subexponential trace in both
directions for this curve. Its proof uses the relation of the
physical coordinates near infinity, valid on the lifts here.
This contradicts the nonzero class, leaving only (11).

Undo the translations, which change $q$ by $O(T^{-1})$ and $R$
by $O(1)$. Put $w=T^{-1/D}$, using $w=1/t$ in Theorem 1. Then
the **fixed** analytic germ
$$
 Q(w)=\frac12\log\!\left(\frac{c_l B_j(w)}{b_j C_l(w)}\right),
                      \qquad Q(0)=0,
$$
written in this local parameter, has leading order $D/2$.
In particular $D$ must be even. With $\gamma$ the coefficient
of $w^{D/2}$ in $Q$, squaring (11) gives the necessary condition
$$
                 -2\xi_0\gamma^2=\beta^2>0.
 \tag{12}
$$
In deriving (12) one can equivalently take the limit of $Rq^2$,
which avoids any choice of a square root. Both waves $d$ and
$-d$ would give the same edge by (1) and disjointness, and the
same $\gamma$, while $\xi_0$ changes sign. They cannot both
satisfy (12). This proves Theorem 2. In Theorem 1 the earlier
necessary condition
$(d_1-i d_2)^2=(c/b)\rho^m$ fixes at most one $m$ by modulus
and then at most two opposite directions. This proves Theorem 1.

## 5. Outcome and scope

**What worked.** A single incident plane has only one signed
transform rate. Reading a finite path from both ends isolates
that sign even if infinitely many different products occur in
the full line. At the opposite ray both traces then have small
growth, so the real-root condition in (10) decides the sign.
The [checks](check_isolated_products.py) test both directions
of the finite path argument, the geometric factors for repeated
ends and the sign in (12).

**Where this stops.** Theorem 2 can still allow nonopposite
directions at distinct products. Repeated products can also
prevent the separation in Section 3. Both theorems assume a
continued parametrization of a planar gap. They do not give
uniqueness or a counterexample for arbitrary obstacles.
