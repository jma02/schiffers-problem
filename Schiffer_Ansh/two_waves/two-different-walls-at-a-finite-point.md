# Comparing different planar walls along a path into both solids

This test uses the phase of the incident plane at a singularity of
the continued boundary equation. It allows two different boundary
maps. Neither nesting nor use of a single conformal map is required.

**An explicit consequence.** For $j=1,2$ let $f_j$ be holomorphic
and one-to-one with nonzero derivative on a neighborhood of the
closed unit disk. Suppose $f_j$ is real on its real diameter,
increases there and continues along $[1,\infty)$ as a strictly
increasing real function. Require a pole at infinity on that
continuation, allowing a convergent expansion in fractional
powers there. Put $D_j=f_j(\mathbb D)$. For every $k>0$ and
every $d\in S^1$,
$$
 u^\infty_{D_1}(\cdot,d)=u^\infty_{D_2}(\cdot,d)
                   \quad\Longrightarrow\quad D_1=D_2 .               \tag{1}
$$
The maps may have different centers $f_j(0)$, degrees and
coefficients. For instance take arbitrary real constants $c_j$,
positive $a_j$ and nonnegative coefficients $b_{jn}$ with
$\sum_{n=2}^{m_j} n b_{jn}<a_j$, and
$$
 f_j(t)=c_j+a_j t+\sum_{n=2}^{m_j} b_{jn}t^n .
$$
The derivative of the perturbation has modulus less than $a_j$
on a slightly enlarged disk, proving injectivity there by
integration on segments. The hypotheses on the positive axis
are immediate. In particular these are maps of the **inside**
of the disk. They need not be univalent on its exterior.

## 1. A path criterion

Identify the plane with $\mathbb C$. For a real analytic Jordan
wall write $S$ for its local holomorphic Schwarz function,
defined by $S(Z)=\bar Z$ on the wall. For example in a regular
holomorphic parametrization $Z=f(t)$ of the unit rim,
$S(f(t))=f^\#(1/t)$ where $f^\#(t)=\overline{f(\bar t)}$.
Write $E_j=\mathbb C\setminus\overline{D_j}$ and
$E_j^\#=\{\bar z:z\in E_j\}$.

**Theorem.** Let $D_1,D_2$ be bounded Jordan domains with regular
real analytic boundaries. Take one piecewise smooth path in the
$Z$ plane starting far outside both domains and ending at a
finite point $Z_*$. For each $j$ assume the following.

* The path either stays in $E_j$ up to its endpoint, or crosses
  the wall once and thereafter stays in $D_j$ until its endpoint.
  A first contact at the endpoint alone is allowed.
* After a crossing the wall function $S_j$ continues along that
  path and its values lie in $E_j^\#$ on the interior part of
  the path. At the terminal point it has a convergent Laurent
  expansion in $(Z-Z_*)^{1/h_j}$ with a finite principal part.
  If the limit is finite, it is required to be in $E_j^\#$.
  Use an ordinary access to this germ, for example a final
  straight segment or an arc in a fixed bounded interval of
  lifted arguments.

Require that for at least one $j$ the path crosses and
$S_j$ tends to infinity. Then (1) holds. The statement includes
each of two prescribed directions separately, even when the
directions are opposite.

For the maps at the beginning take the path along the real axis
from large positive $Z$ down to $Z_*=\max(f_1(0),f_2(0))$.
The real points of $\overline{D_j}$ form exactly the interval
$f_j([-1,1])$ by injectivity and conjugation. After a crossing
use $S_j(f_j(t))=f_j(1/t)$ with $0<t<1$. The reflected value
is strictly beyond the rightmost **real-axis** point of the
domain. At a center the inverse parameter has a simple zero.
The prescribed behavior at infinity therefore gives precisely
the terminal expansion. This proves the explicit consequence
once the path criterion is established.

## 2. Using common data on the path

Suppose the complex patterns agree. Write $Z=x_1+i x_2$,
$W=x_1-i x_2$, $p=k^2/4$. The physical total fields coincide in
the unbounded common exterior by Rellich. Their complexifications
have a common initial germ near a distant point and satisfy
$$
 U_{ZW}=-pU,\qquad P(Z,W)=e^{\eta Z+\sigma W},\qquad
             \eta\sigma=-p,\quad \eta\sigma\ne0,                    \tag{2}
$$
where $P$ is the incident plane. For the complex conjugate
physical fields the same statements hold with $(-\eta,-\sigma)$.
They have incoming remainders. Conjugation here uses no extra
measurement.

Fix a distant $W_0$ in both reflected exteriors. For each domain
continue the horizontal trace at $W_0$ along the given $Z$ path.
At the start use the same physical determination for both,
taking $W_0$ conjugate to the initial point if desired.
On the exterior part the Green representation gives the product
of the lifted exterior charts in the independent coordinates.
At a crossing use the local analytic Dirichlet germ and then the
zero $U(Z,S_j(Z))=0$. More explicitly, on the reflected exterior
cover with the chosen lift of $S_j$ we solve
$$
 \partial_Z U_W(Z,W)=-p\int_{S_j(Z)}^W U_W(Z,v)\,dv,\qquad
 U(Z,W)=\int_{S_j(Z)}^W U_W(Z,v)\,dv .                              \tag{3}
$$
The initial lift is fixed by the physical wall. The lift of the
return to $W_0$ is the one fixed by the initial exterior path.

For clarity, at the crossing one first carries the local solution
across the wall in $Z$ along any fixed compact path in $W$ by
integrating the mixed equation on a rectangle. The two known
edges are a short edge of the local solution and a vertical
edge in the original exterior product. The series has majorant
$\sum C^l/(l!)^2$ on compact paths. Continue on the interior
part by (3) on compact pieces of the $W$ cover containing the
moving endpoint and the required paths. One may use rectangles
in a logarithmic exterior conformal coordinate with an initial
analytic collar. The primitive is bounded in supremum norm
on each such rectangle, so iteration in $Z$ has the ordinary
factorial bound. This gives the horizontal continuation, even
at a critical point of $S_j$. A finite terminal value in the
reflected exterior gives a bounded continuation at $Z_*$ in
the fractional parameter, since $dZ$ has finite length along
a radial approach and the primitive stays bounded. A first
contact at the endpoint is covered by the local analytic germ.
These are the mixed-equation continuation arguments of the
[earlier proof](two-levels-at-a-branched-center.md), now used
on a specified path.

By uniqueness of analytic continuation the resulting
$U(Z,W_0)$ is the same for the two obstacles. Near a pole
we can follow any fixed number of terminal turns, since the
reflected point then stays in a large exterior annulus or
beyond. A fixed initial portion of the $Z$ path gives, at its
last point $Z_0$, the estimate
$$
 |(U-P)(Z_0,W)|+|\partial_W(U-P)(Z_0,W)|
                                  \le C e^{C\sqrt{|W|}}              \tag{4}
$$
at large $W$ on bounded intervals of lifted arguments. This
holds initially from the compact Green layer, including for
the incoming kernel. Transport in $Z$ on a fixed compact path
uses the mixed equation for $U-P$ with one bounded edge and
one of length $O(1+|W|)$, giving (4) by ordered integration.
Use a sufficiently remote $W_0$ so that the exterior of a
fixed circle through $W_0$ is common to both charts.

When the two reflected values are close in the plane, their
lifts from $W_0$ may differ by a fixed number of turns at
large $W$. At the **same** projected $W$ the two corresponding
values differ by $O(e^{C\sqrt{|W|}})$ uniformly as $Z\to Z_*$
along a terminal ray. In fact the determinations via a common
large-$W$ path agree by the common germ and the mixed equation.
In each reflected exterior the other access differs from
such a path by whole turns, since the solid is Jordan. One
turn adds an entire regular Bessel layer from the logarithmic
term in Green's formula. This identity continues also in $Z$,
and the increment has the stated bound for bounded $Z$ by
the Bessel series. See the
[turn calculation](two-zeros-at-an-essential-end.md). The number
of turns is fixed on each continuous comparison of nearby lifts.
This also explains why large values of order $e^{c|W|}$ can
be compared without identifying the two sheets.

## 3. The exponential visible at a pole

Use a common integer $h$ divisible by both terminal denominators
when both exist. Along a ray in the small parameter write
$Z=Z_*+\omega t^{-\nu}$, $t\to+\infty$, $|\omega|=1$, with
$\nu>0$ chosen so that for the pole being considered
$$
 Y(t)=S_j(Z(t))=c t+O(t^{1-\delta}),\qquad c\ne0,\quad\delta>0 .
$$
For example if the pole order in $(Z-Z_*)^{1/h}$ is $m$, take
$\nu=h/m$. Then $Y'(t)\to c$.
Write $V=U-P$, $g(t)=V(Z(t),W_0)$ and
$\beta=\Re(\sigma c)$. We claim
$$
\begin{array}{ll}
 g(t)=-P(Z(t),Y(t))(1+o(1))&\text{if }\beta>0,\\
 |g(t)|\le C_\epsilon e^{\epsilon t}\quad(\epsilon>0)
                                           &\text{if }\beta\le0 .
\end{array}                                                        \tag{5}
$$

We record the estimates carefully since they will also give the
smaller terms used below. Define $J(z)=\sum_{l\ge0} z^l/(l!)^2$.
For $Z_0=Z(t_0)$ and $f(W)=V(Z_0,W)$ the two-edge formula is
$$
\begin{aligned}
 V(Z(t),W)={}&g(t)+\int_{W_0}^W f'(v)
             J(-p(Z(t)-Z_0)(W-v))\,dv\\
 &-\int_{t_0}^t g(s)\partial_s
             J(-p(Z(t)-Z(s))(W-W_0))\,ds.                          \tag{6}
\end{aligned}
$$
Indeed the mixed equation and the prescribed edge values give
the usual two derivative integrals and the corner value, then
integration by parts in $s$ gives (6). Equivalently differentiate
(6) and use $J'+zJ''=J$. The middle term is $O(e^{C\sqrt t})$
for $|W|\le C_0 t$ on the required lifted exterior paths by (4).
The last kernel in absolute value is at most
$$
 C t |Z'(s)|\exp(C\sqrt{t|Z(t)-Z(s)|}) .                           \tag{7}
$$

At $W=Y(t)$ the left side of (6) equals $-P(Z(t),Y(t))$.
For $\beta>0$ use the weight $E(t)=\exp(\Re(\sigma Y(t)))$.
For $\beta\le0$ use $E(t)=e^{\epsilon t}$. After increasing
$t_0$ we have $E(s)/E(t)\le e^{-\gamma(t-s)}$ for $s\le t$,
with $\gamma>0$. On $s\le t/2$ the weighted kernel integral
from (7) is exponentially small. For $t/2\le s\le t$ use
$|Z(t)-Z(s)|\le C t^{-1-\nu}(t-s)$. Its weighted integral
is bounded by
$$
 C t^{-\nu}\int_0^\infty
                   e^{-\gamma v+C\sqrt{t^{-\nu}v}}\,dv=O(t^{-\nu}).
$$
Thus $|g(t)|/E(t)$ is bounded. For instance, past a sufficiently
large fixed time its running maximum is bounded by a constant
plus half that maximum, with the initial compact interval
included in the constant. Substituting the bound into (6)
at the zero proves (5). The same proof works for
$Z(t)=Z_*+a t^{-\nu}+O(t^{-\nu-\delta})$ with differentiated
convergent expansions and $a\ne0$.

A pole on just one side is impossible by choosing a ray where
its $\beta$ is positive, since the other horizontal trace would
be bounded. Two different pole orders are likewise impossible
by choosing growth for the higher order and using both bounds
in (5) for the lower. For equal pole orders the complex leading
coefficients must agree. Indeed along each ray the positive
part of the limiting real exponential rate is the same by
(5). The angle of the fractional parameter can vary through
a full turn. Thus the positive parts of the two real sinusoids
agree, which determines both coefficients.

Now take a ray where both rates are positive. The horizontal
trace is common, so by (5),
$$
           \exp(\sigma(S_2(Z)-S_1(Z)))\longrightarrow1 .
$$
On the connected terminal ray the difference therefore tends
to a constant $C_0\in(2\pi i/\sigma)\mathbb Z$, by the local
logarithm at 1. The Laurent series in the common fractional
parameter then has no negative terms in the difference, and
its constant term is $C_0$ on every continuation in that
parameter. For two nonparallel waves one could stop the phase
comparison here. The two lattices intersect only at zero.
We next eliminate every nonzero period for one prescribed wave.

## 4. Removing the whole-period ambiguity

Use $y=S_1(Z)$ as large parameter and write
$$
 Z=z(y)=Z_*+a y^{-\nu}+O(y^{-\nu-\delta}),\qquad
 \Delta(y)=S_2(z(y))-y=C_0+o(1),
$$
where $a\ne0$, $\nu>0$ and the series converge in fractional
powers of $1/y$ by inversion on a finite cover. Choose the ray
$\sigma y>0$ real, with $r=|y|$. For bounded complex $w$ we
claim, on the first determination,
$$
 \frac{V_W(z(y),y+w)}{P(z(y),y)}
     =p\left(\frac{z'(y)}{\sigma}
                    -\frac{z''(y)}{\sigma^2}\right)
                                +o(r^{-\nu-2}).                     \tag{8}
$$
Here primes denote differentiation in the complex coordinate
$y$. The second term of (8) is needed even when the first
term is already small.

Integrate $V_{ZW}=-pV$ along that ray from a fixed $y_0$.
For $\xi$ between $y_0$ and $y$ this gives
$$
 V_W(z(\xi),W)=V_W(z(y_0),W)
                    -p\int_{y_0}^{\xi} z'(s)V(z(s),W)\,ds .         \tag{9}
$$
For $|W|\le 2r$ on the large exterior lifts in question, (6)
and the estimate on $g$ bound $|V(z(s),W)|$ by
$C e^{\Re(\sigma s)+C\sqrt r}$, with polynomial factors
absorbed in the last exponential. For $|s|\ge r/4$ improve
this to $C e^{\Re(\sigma s)}$ by (6)–(7), since $|W|\le8|s|$.
Consequently for $r/2\le|\xi|\le r$,
$$
 |V_W(z(\xi),W)|\le C r^{-1-\nu} e^{\Re(\sigma\xi)} .
$$
Use this on the segment from $\xi$ to $y+w$. The first zero gives
$$
 V(z(\xi),y+w)=-P(z(\xi),\xi)
   +O\big((1+|y-\xi|)r^{-1-\nu}e^{\Re(\sigma\xi)}\big).
$$
Substitute in (9) at $\xi=y$. After division by $P(z(y),y)$
the early part has exponentially small cost and the integrated
error is $O(r^{-2-2\nu})$. Integrate
$p\int_{y/2}^y z'(s)e^{\eta z(s)+\sigma s}\,ds$ by parts twice
against $e^{\sigma s}$. The term involving $z'(y)^2$ is
$O(r^{-2-2\nu})$ after normalization and the second derivative
of $z'e^{\eta z}$ is $O(r^{-3-\nu})$. This proves (8) since
$\nu>0$.

Subtract the two zero values, integrating in $W$ from $y$ to
$y+\Delta(y)$ on the first determination. The lift discrepancy
from Section 2 costs $O(e^{-c r})$ after division by $P(z(y),y)$.
Thus
$$
 e^{\sigma\Delta}-1+
 p\Delta\left(\frac{z'}{\sigma}-\frac{z''}{\sigma^2}
                         +o(r^{-\nu-2})\right)=O(e^{-c r}).         \tag{10}
$$
If $C_0=0$, this gives $\Delta=O(e^{-c r})$ because the
coefficient after factoring $\Delta$ tends to $\sigma\ne0$.
A convergent fractional series with this decay is identically zero.

If $C_0\ne0$, (10) first gives
$\Delta-C_0=O(r^{-1-\nu})$. Expanding again, its square is
$o(r^{-2-\nu})$, and
$$
 \Delta=C_0-\frac{p C_0}{\sigma^2}z'
                 +\frac{p C_0}{\sigma^3}z''+o(r^{-2-\nu}).         \tag{11}
$$
The same formulas apply to the conjugate physical field,
with $-\sigma$ on the ray $-\sigma y>0$. Both wall functions
are unchanged since the conjugate field vanishes on the same
real walls and their holomorphic zero germs. Continue the
fractional parameter to this ray, keeping the local inverse
$z(y)$ and both wall functions on the continued determinations.
This is permitted by the terminal pole expansions and (3).
An asymptotic identity between convergent fractional series
through a given order fixes their coefficients through that
order, so (11) itself continues with the same remainder order.
Its $z'$ coefficient is unchanged by $\sigma\mapsto-\sigma$,
and the $z''$ coefficient changes sign. Subtraction gives
$$
                 2p C_0 z''(y)/\sigma^3=o(r^{-2-\nu}).
$$
But $z''(y)\sim a\nu(\nu+1)y^{-2-\nu}$. This is impossible.
Hence $S_1=S_2$ as terminal germs.

## 5. Returning to the real walls

Continue the identity of the two germs backwards until the last
of the original crossings. If only one wall was crossed there,
the point $Z$ is strictly inside the other solid. Its reflected
value on the crossing wall is $\bar Z$ and hence cannot lie in
the reflected exterior of the other, contrary to the hypothesis.
Thus the crossings coincide. The equal Schwarz germs give the
same regular real arc there. Indeed $S(Z)=\bar Z$ locally cuts
out that arc, as is seen in the regular rim parameter. Analytic
continuation of connected regular real analytic Jordan curves
then gives equality of both walls and their interiors. This
proves (1).

The [independent disk-series check](check_reflected_end.py)
tests (8) for $p=1$, $z(y)=1/y$ and $\sigma=\pm1$. It uses
the outgoing and incoming Hankel series on the respective
growing rays. The scaled expression
$y^3(V_W/P+\sigma/y^2)$ is predicted to tend to $-2$.
Its real part was $-2.171,-2.080,-2.039,-2.019$ at
$|y|=40,80,160,320$, respectively, for both signs.
This is a check on a local asymptotic formula, with no
numerical step in the theorem.

The path test determines the entire reflected germ at the
singularity. Leading exponential growth alone only locates its
principal part and leaves a possible whole-period displacement.
The second derivative in (8) removes that displacement even for
opposite incident directions. The proof does not construct a path
of the specified kind for arbitrary obstacles. It requires the
continued reflected points to stay in their respective exteriors,
and it uses the finite fractional expansions at the endpoint.
