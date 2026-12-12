# Two local wall arcs can distinguish two prescribed plane waves

This test concerns bounded planar sound-soft obstacles $D,D'$ with
$C^2$ boundaries and connected exteriors, allowing multiple material
components. They need not be nested. It uses one short analytic
arc of each wall, with no global analyticity assumption.

Identify the real plane with the complex $X$ plane. In the
complexified equation use independent variables
$X=x_1+i x_2$, $Y=x_1-i x_2$. At a real analytic regular wall arc
write $X=S(Y)$ for its holomorphic reflection equation. Concretely,
if $X=\gamma(u)$ parametrizes the arc for real $u$, continue
$\gamma$ holomorphically and set
$S(\overline{\gamma(\bar u)})=\gamma(u)$. This specifies the germ
without a choice of coordinates on the arc.

## 1. A test on a line and an explicit example

Suppose, after a rigid motion, $x_*<x_o<x_i$ are real points
with the following properties.

* The segment $[x_*,x_i)$ is in the fluid of $D$. The point $x_i$
  belongs to a real analytic arc of $\partial D$ with reflection
  equation $X=S_i(Y)$.
* The point $x_o$ belongs to a real analytic arc of $\partial D'$
  facing the unbounded common exterior. More precisely, a short
  open arc about it is in the fluid of $D$ and on the frontier of
  that exterior. Write its equation as $X=S_o(Y)$.

Use an auxiliary real interval $v_o<v_i<v_*$ and a function $Y(v)$
holomorphic near $[v_o,v_*)$, taking $[v_o,v_i]$ increasingly
onto $[x_o,x_i]$ with positive derivative there. At $v_*$ allow
a regular value or a simple pole. Suppose the germs
$$
       q_o(v)=S_o(Y(v)),\qquad q_i(v)=S_i(Y(v))
$$
at $v_o,v_i$ respectively have holomorphic continuations along
their intervals up to and including $v_*$. Require
$$
\begin{aligned}
 &q_o([v_o,v_*])\subset [x_*,x_i),\qquad
 q_i((v_i,v_*])\subset [x_*,x_i),\\
 &q_i(v_*)=q_o(v_*)=x_*,\qquad
 0<|q_i'(v_*)|,\qquad |q_o'(v_*)|<|q_i'(v_*)|.
\end{aligned}
 \tag{1}
$$
Only the continuations of the composite germs are needed past
$v_i$. In particular the second coordinate need not stay in
physical fluid there.

**Theorem.** Under (1), at every $k>0$ and for any two distinct
unit incident directions $d_1,d_2$,
$$
       u_D^\infty(\cdot,d_j)\ne u_{D'}^\infty(\cdot,d_j)
                     \quad\text{for at least one }j\in\{1,2\}.
 \tag{2}
$$
This includes opposite directions. A finite endpoint value of
$Y$ suffices for either wave alone. If $Y$ has a simple pole,
put $A=q_i'(v_*)$, $B=\operatorname{Res}_{v_*}Y$,
$\lambda=q_o'(v_*)/q_i'(v_*)$. For a coincidence even for one
wave it is necessary that for some positive integer $n$,
$$
              J_n(k\sqrt{AB})=0,\qquad
              J_n(k\sqrt{\lambda AB})=0 .
 \tag{3}
$$
When $\lambda=0$ the proof excludes a one-wave coincidence
altogether.

For example, define
$$
 g(z)=\frac9{32}+\frac{155}{96}z+\frac1{16}z^2,\qquad
 F(w)=w+\frac{e}{w+1/4}+b(1-1/w)^{5/2}.
 \tag{4}
$$
Here $e,b$ are sufficiently small real constants, $e\ne0$.
The power uses the branch positive on the negative real $w$
axis. Only the following short arcs, for real $u$ near zero,
are required,
$$
      X_i(u)=F(-\exp(iu)),\qquad
      X_o(u)=F(g(-\exp(iu))).
 \tag{5}
$$
Use the line and exposure assumptions above with
$x_*=F(-4)$, $x_o=F(-61/48)$, $x_i=F(-1)$.
Indeed $F$ is increasing on $[-4,-1]$ by smallness, and we can take
$$
  v_o=-61/48,\quad v_i=-1,\quad v_*=-1/4,\quad Y(v)=F(v),
  \qquad q_i(v)=F(1/v),\quad
  q_o(g(z))=F(g(1/z)).
$$
These formulas follow on the arcs by conjugation and then by
holomorphy. As $z$ increases from $-1$ to $-1/3$, $g(z)$
increases from $-61/48$ to $-1/4$, while $g(1/z)$ decreases to
$-4$, since $g'>0$ on $[-3,-1/3]$. Thus (1) holds, with
$$
     \lambda=\frac{(1/4)^2}{(1/3)^2}
                \frac{g'(-3)}{g'(-1/3)}=\frac{1071}{2416}.
$$
The singularity is a simple pole with $B=e$. The example allows
either sign, including the case $AB>0$.

For actual closed solids take the images under $F$ of the unit
rim and $g$ of that rim. The polynomial $g$ is univalent on a
neighborhood of the closed disk by its divided difference.
Its image contains the closed unit disk since $155/96>1+9/32+1/16$
by Rouché's theorem. The perturbation in $F$ has divided differences
of modulus less than one on $|w|\ge1$ for small coefficients.
For the power term this follows by integrating the bounded
derivative of $(1-z)^{5/2}$ on the closed unit disk and using
$|1/w-1/v|\le|w-v|$. The rational term follows directly.
Thus $F$ is univalent there and gives regular $C^2$ walls,
with the inner parametrization only $C^2$ at $w=1$ if $b\ne0$.
The real interval in (1) is free by univalence. One can also
change either wall away from the two arcs or add other components,
so long as the line, exposure and admissibility assumptions hold.

The example with $b\ne0$ and the local modifications distinguish
this result from the [earlier rational-map theorem](../scratchpad2/rational-centered-continuation.md).
That theorem already gives one-wave uniqueness when both **entire
exterior maps** are rational. Our [eccentric-circle argument](two-waves-and-eccentric-circles.md)
used a common map on the full exterior. Below an angular calculation
replaces the strip energy argument for the simple pole.

## 2. Continuing through the inner arc

Suppose the patterns agree for the directions under consideration.
By Rellich's lemma, the total fields for $D$ vanish on the exposed
arc of $D'$. They also vanish on the indicated arc of $D$.
The vector consisting of these fields and their physical conjugates,
complexified after conjugation, has both zero identities. For a
component $U$ expressed in $(X,v)$ the mixed equation is
$$
 U_{Xv}=-pY'(v)U,\qquad p=k^2/4 .
$$

We check that the two zeros are on the same determination at the
meeting point. Over the real fluid segment, the Green kernels
from the boundary of $D$ have holomorphic branches in the two
variables on products of small simply connected neighborhoods
of compact subsegments. The logarithms of $X-y$ and $Y-\bar y$
for a source point $y$ can be continued along the segments
without winding, starting with their physical sum. Thus the
outer identity $U(q_o(v),v)=0$ holds up to $v_i$ from the left.

The analytic Dirichlet germ at $x_i$ continues the field across
that point in both characteristics. It agrees with the horizontal
continuation from the segment by uniqueness on the real exterior
side. To extend also over the full compact $X$ segment at $v_i$,
use a horizontal edge just before $v_i$ and a vertical edge in
that germ. Integration of the mixed equation on rectangles costs
a convergent series $\sum C^j/(j!)^2$ by ordering both primitives.
This gives the desired product germ, so the outer identity persists
as the inner identity begins. In particular independent branches
have not been chosen for the two arcs.

For $v_i<v<v_*$ continue by the linear equation
$$
  D_0=U_X,\qquad
  \partial_v D_0(X,v)=-pY'(v)\int_{q_i(v)}^X D_0(S,v)\,dS,
  \qquad U(X,v)=\int_{q_i(v)}^X D_0(S,v)\,dS .
 \tag{6}
$$
The subscript distinguishes the derivative from the obstacle $D$.
On a thin convex neighborhood of the segment, primitives between
points in its closure are bounded operators in supremum norm.
Use a slightly enlarged initial germ to work on that closure.
All endpoints stay on the segment, so continuation works on
each compact parameter path, including lifted turns about $v_*$
on a sufficiently small punctured disk. The outer zero persists
by analytic continuation. Formula (6) uses no information about
the other components of the obstacle away from the paths.

Put $a=x_*$, change local parameter to $t=q_i(v)-a$ and write
$q_o(v)=a+t h(t)$. Then $h$ is holomorphic, $h(0)=\lambda$,
$|\lambda|<1$. If $Y$ stays finite, the initial-term argument of
[Section 2 for eccentric circles](two-waves-and-eccentric-circles.md)
applies directly. For a first term $C(X-a)^j$ of the limiting
$D_0$, (6) changes this on a disk of radius $O(|t|)$ by
$O(|t|^{j+1})$. Its integral between the two zeros then has
nonzero leading coefficient $C(1-\lambda^{j+1})/(j+1)$ at
order $t^{j+1}$. Identically zero limiting derivative is ruled
out by invertibility of (6) for a regular endpoint.

## 3. One turn gives a finite-dimensional space

It remains to consider $Y(t)=AB/t+O(1)$ with $AB\ne0$.
As before take the complex span $\mathcal V$ of the fields,
their physical conjugates, and all their continuations around
$t=0$ in both directions. All satisfy
$$
       U(a+t,t)=U(a+t h(t),t)=0 .
$$
Choose $r>0$ small so that $|h(t)|\le l<1$ for $|t|\le r$ and
a fixed $X$ disk about $a$ of radius greater than $2r$ is available.
For $U\in\mathcal V$ write
$$
 G(z,t)=U(a+t z,t)-U(a,t)=\sum_{j\ge1} c_j(t)z^j .
$$
We have $U(a,t)=-G(h(t),t)$ and $G(1,t)=G(h(t),t)$.
Integrating the mixed equation in $X$ gives
$$
 tG_t=zG_z+K_t G,\qquad
   (K_t G)(z)=-p t^2Y_t\int_0^z\big(G(w)-G(h(t))\big)\,dw .
 \tag{7}
$$
In the coefficient space $\ell^2$ of series with zero constant
term, point evaluation at $h(t)$ is bounded by Cauchy–Schwarz.
The factor $t^2Y_t$ stays bounded, so $K_t$ has uniformly bounded
norm. The output coefficients in orders $j\ge2$ are
$-p t^2Y_t c_{j-1}/j$.

Take $t=r\exp(i\theta)$, $0\le\theta\le2\pi$, on one lift.
With $R_\theta G(z)=G(e^{i\theta}z)$, integration of (7) gives
$$
 G_\theta=R_\theta G_0+
           i\int_0^\theta R_{\theta-u}K_{r e^{iu}}G_u\,du ,
 \tag{8}
$$
where subscripts on $G$ now denote the value at the angle.
This equation defines bounded linear solution operators
$G_u=T_u G_0$ on $\ell^2$, uniformly for one turn, by iterating
the integral or Gronwall. They are strongly continuous, as are
their adjoints. Indeed each iterated term is an integral of
finite products of rotations and norm-continuous $K_t$, and
the series converges uniformly in operator norm by the factorial
bound. The rotations and their adjoints are strongly continuous.

The map $G_0\mapsto G_\theta(h(r e^{i\theta}))$ into
$L^2(0,2\pi)$ is compact. So is the integral in (8) evaluated
at $z=1$. For the first assertion the evaluation functional
depends continuously in norm on the angle before applying
$T_\theta$, hence also afterwards by strong continuity of the
adjoints. For the second, evaluation of $R_{\theta-u}K_{r e^{iu}}$
at 1 gives a norm-continuous family of functionals on the closed
triangle. The coefficients in its sum are uniformly square
summable with tails bounded by a constant times
$(\sum_{j>m}j^{-2})^{1/2}$, from the division by $j$ in (7).
Composition with $T_u$ and integration leave a norm-continuous
family indexed by $\theta$. Each map is thus compact even into
continuous functions, by uniform approximation with piecewise
linear interpolation in $\theta$.

For actual fields $G_\theta$ is holomorphic past the unit circle.
Therefore (8) at 1 and the second zero imply
$$
              \sum_{j\ge1}c_j(r)e^{ij\theta}
                       =(\mathcal K G_0)(\theta)
 \tag{9}
$$
for one compact linear operator $\mathcal K$ into $L^2$.
The left map is an isometry with normalized angular measure.
The solution space of (9) must be finite-dimensional, since a
sequence of orthonormal vectors would have images on the right
with a convergent subsequence. Finally $G_0$ determines $U$
by its value at the zero and (6). Thus $\dim\mathcal V<\infty$.

## 4. Why two physical incidences are impossible

For completeness, we give the application of the
[return argument](two-waves-and-eccentric-circles.md) to these
local hypotheses. Let $M$ be continuation once around $t=0$.
First $\dim\ker(M-I)\le2$. On each bounded argument interval
the solutions grow at most polynomially in $1/|t|$ for
$X=a+t z$ on compact $z$ disks. Indeed along a fixed ray (7)
in the time $-\log |t|$ has diagonal part $-j$ and a bounded
integral term. The contraction of the diagonal evolution and
Gronwall give this statement on the unit disk, and on any fixed
larger disk by rescaling. Take the starting radius smaller
if necessary. Recover the constant term from $G(h(t),t)$.

An invariant solution has a Laurent leading term $t^{-j}L(z)$,
$j\in\mathbb Z$, and obeys
$$
 z L''+(j+1)L'+pAB L=0,\qquad L(1)=L(\lambda)=0.
$$
The analytic solution at zero is unique up to scale for each
$j$, proportional to $z^{-j/2}J_{|j|}(k\sqrt{ABz})$ by its
[Taylor series](https://dlmf.nist.gov/10.2.E2). By
[Siegel's theorem on common Bessel zeros](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/ezeros.pdf#page=2),
$L(1)=0$ determines $|j|$. Leading-term cancellation bounds the
dimension by two. Two independent invariant solutions require
both signs for some $|j|=n>0$, hence (3). If $\lambda=0$, the
solution for $j=n>0$ is nonzero at zero, leaving at most one.

Take horizontal traces at all initial $v$ in an open exterior
patch just before $v_i$, modulo entire functions of $X$ bounded
by $C\exp(C\sqrt{1+|X|})$. The resulting linear map annihilates
$(M-I)\mathcal V$. Indeed, with $J$ denoting the primitive from
$a$, we have $U_t=-pY_t JU+U_t(a,t)$. The propagator after the
circuit is the identity. The increment is an integral of the
scalar forcing against
$$
       \sum_{j\ge0}\frac{[-p(Y_{\rm end}-Y(t))(X-a)]^j}{(j!)^2}.
$$
This gives exactly an entire function of the stated growth.
The increment can be carried back by (6) with entire primitives
along the compact return path, including through $v_i$ by local
regularity of $q_i$. The growth estimate persists by the same
series estimate on straight segments as in
[Section 4 of the preceding proof](two-waves-and-eccentric-circles.md).
By finite-dimensionality the rank of the trace map is at most
$\dim\ker(M-I)$.

Distinct signed incident directions contribute independent
exponentials in $X$ modulo this growth, by taking a ray of
maximal real growth for each in turn. The Green layer terms on
the physical determinations are of the smaller growth for fixed
exterior $Y$ along such rays, by the Bessel series. One incidence
and its conjugate require two dimensions. Two nonopposite
incidences require four, which is impossible.

For opposite directions the two exponentials would already
span the image. Therefore $U_1-\overline{U_2}=w_1-\overline{w_2}$
and its conjugate, with $w_j$ the scattered fields, must map to
zero. Both then have zero change on a turn in $X$ around **all**
components of $D$ at fixed $Y$. The identity continues from the
initial open patch in the second coordinate throughout its lifted
exterior. The [angular expansion argument](two-waves-and-eccentric-circles.md)
uses just such a circuit. In detail, at large radii centered at
$a$ let $a_l,b_l$ be the outgoing and incoming coefficients of
$w_1,\overline{w_2}$ respectively in order $l\in\mathbb Z$,
using Hankel orders $|l|$. The circuit gives opposite changes
$-2J_{|l|}$ and $2J_{|l|}$ in the radial factors, after the
angular sign is included. Thus $a_l+b_l=0$. Their difference
is the regular Bessel series with coefficients $2a_l$, entire
in the independent coordinates by the factorial decay from an
enclosing circle. It therefore gives its own continuation on (6).
At $X=a$, polynomial growth in $1/|t|$ on a full turn implies
polynomial growth in $Y$ for both this entire solution and its
conjugate, by the simple pole. Their restrictions there are
polynomials. The coefficients of $(Y-\bar a)^l$, $l\ge0$, on
this slice are $2a_{-l}(k/2)^l/l!$ and
$2\overline{a_l}(k/2)^l/l!$. Thus the outgoing sum of $w_1$
is finite. It must be regular at the fluid point $a$ by
continuation in the connected exterior minus $a$. Each Hankel
order is singular there, so angular projection gives $w_1=0$,
impossible for the sound-soft condition. This proves (2).
$\square$

**What worked and what remains.** The two zero conditions
produce an isometry equal to a compact map on the allowed
Taylor data. The return argument therefore works using just
the two local arcs. For general obstacles the reflected germs
may fail to continue, meet on different determinations or have
no such meeting at all. Neither a pair of arbitrary analytic
arcs nor connectedness alone supplies (1).
The [exact checks](check_two_arcs.py) cover the example and
the coefficient identities in (7).
