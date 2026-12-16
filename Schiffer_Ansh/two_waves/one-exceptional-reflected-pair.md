# One exceptional reflected pair of poles in a planar gap

Let $K,W$ be bounded Jordan domains with $\overline K\subset W$.
Allow common obstacle components $A$ at positive distance outside
$\overline W$, including $A=\varnothing$. Assume $C^2$ boundaries
and connected exteriors for $K\cup A$ and $W\cup A$. Suppose $F$ maps
$a<|t|<1$ conformally onto $W\setminus\overline K$, with the inner
circle going to $\partial K$. Require $F$ to be holomorphic and
injective on a neighborhood of the closed annulus.

**Corollary.** Suppose $F$ is rational and finite at infinity.
Suppose its only poles in $\mathbb C^*$ are $P$ and $Q$, where
$|P|>1$ and $Q=r^2/\bar P$ lies inside $|t|<a$, for $r=a$ or $1$.
If $|P|$ is not an integral power of $a$, then for every $k>0$ and
every incident direction $d$,
$$
 u^\infty_{K\cup A}(\cdot,d)\ne u^\infty_{W\cup A}(\cdot,d).
 \tag{1}
$$
The orders at $P,Q$ and zero are arbitrary. In particular the two
obstacles are distinguished by either of two prescribed waves,
including opposite incidences.

Here is a more general version. As in the
[pole orbit argument](pole-orbits-of-the-gap-map.md), allow $F$
meromorphic in the finite plane off a compact set of length zero
inside $|t|<a$, containing zero. Take a pole $P$ outside the unit
circle reachable from the gap by a path in this plane along which,
up to the endpoint, $F$ is finite and in the exterior of $K\cup A$.
Write $n(z)$ for the pole order at $z$, zero at regular points.
Use the following doubly infinite sequence, with labels and weights for $j\in\mathbb Z$
$$
 H_j:\ a^{2j}P,\quad V_j:\ a^{-2j}/\bar P,\qquad
 \operatorname{weight}(z)=n(z).
$$
Require these labels to avoid the exceptional compact set. Join
$H_j$ to $V_j$ and $V_{j-1}$. Keep the vertices distinct even if
some labels coincide. For example the ordering near $H_0$ is
$$
 \cdots - H_{-1} - V_{-1} - H_0 - V_0 - H_1 - V_1 -\cdots .
$$
The weight of an edge is the sum of its two endpoint weights.

**Theorem.** Put $D=n(P)$. Cut one of the two edges at $H_0$,
with opposite endpoint of weight $E\ge D$. Suppose

* every remaining edge on the $H_0$ side has weight $<2D$,
* every remaining edge on the opposite side has weight $<D+E$.

Then (1) holds. If every edge has weight $<2D$, (1) already
follows from the earlier pole orbit test. The new case allows
the cut edge to have weight arbitrarily large compared to $2D$.
For $E=D$ no assumption is made on the lower terms of the two poles.

For the corollary, the only nonzero weights occur at $H_0$ and
the opposite vertex of the indicated edge. Indeed the two label
sequences are disjoint by the assumption on $|P|$. Use the old test
if $E<D$. Reachability follows by
[properness in Section 3](pole-orbits-of-the-gap-map.md#3-comparing-with-the-physical-wave).
The component above the exterior containing the gap maps onto the
exterior with infinity included, since the inner rim maps to
$\partial K$. Its preimage of infinity must contain $P$.

## 1. What is preserved when a path crosses the cut twice?

Suppose the two patterns agree. Write $p=k^2/4$,
$F^\#(v)=\overline{F(\bar v)}$. In independent coordinates
$X=x_1+i x_2$, $Y=x_1-i x_2$ the total field of $K\cup A$ satisfies
$U_{XY}=-pU$. By the Dirichlet condition and Rellich's lemma,
$$
 U(F(t),F^\#(r^2/t))=0\qquad(r=a,1)
 \tag{2}
$$
as germs at the two rims. We use the continuation from the collar
and the two integral formulas in
[Sections 1 and 3 of the rational gap proof](rational-maps-of-the-gap.md).

Use a common local variable $w$ near zero for the chain,
$$
 t_j=a^{2j}P e^w,\qquad v_j=1/t_j,\qquad
 B_j(w)=F(t_j),\qquad C_j(w)=F^\#(v_j).
$$
The labels of the vertical variables are their conjugates at $w=0$.
The two diagonals are indeed the indicated edges, since
$a^2/t_j=v_{j-1}$. We work on logarithmic covers of punctured
$w$-disks and may always shrink the disks. Bounds are uniform on
each bounded interval of lifted angles, with constants depending
on that interval and on the determination.

Use $\beta=D-1/4$ on the $H_0$ side and
$\beta=(D+E)/2-1/4$ on the opposite side. At each vertex identify
two holomorphic traces if their difference satisfies
$$
                   |f(w)|\le C\exp(C|w|^{-\beta}).
 \tag{3}
$$
Call this the zero class. Cauchy's inequality gives the same bound
for derivatives, with new constants. All compact changes of the
other coordinate preserve the zero class. In fact, if the varying
coordinate $B$ has order $j$, the rectangle formula costs at most a
polynomial times $\exp(C|w|^{-j/2})$, and $j/2<\beta$ by the
remaining incident edge on this side. Radial paths with bounded
turns have $B$-length $O(1+|w|^{-j})$.

We must keep track of **which value of the other coordinate is
fixed** even for traces outside the zero class. For a horizontal
trace at $Y=y$ use as its class at $Y=0$ the class of $T_{-y} f$,
where
$$
 I f(w)=\int_{w_*}^w f(s)B'(s)\,ds,\qquad
 T_b f=\sum_{m\ge0}\frac{(-p b)^m}{m!}I^m f .
 \tag{4}
$$
Use the analogous convention vertically. This normalization needs
no actual access to the physical value zero. The ordered integrals
give the bound $\sum_m(p|b|L)^m/(m!)^2$ times the supremum of $f$
on a path of $B$-length $L$. Thus (4) acts on the classes and
$T_bT_c=T_{b+c}$ by multiplication of the series at a fixed base.
For a solution, variation of the fixed coordinate by $b$ transports
the trace by $T_b$ up to the zero class. Indeed integrate the mixed
equation from $w_*$ to $w$ to get the evolution $-pI$ in the fixed
coordinate plus a term constant in $w$. Integrating that source over
the compact history costs $O(\exp(C\sqrt{1+L}))$, by (4) on the
constant function. This calculation also works on a parametrized
path through critical points by multiplying by the coordinate
derivative. Changing $w_*$ has the same effect, since the change
of the primitive in this evolution is constant in $w$. Thus the
normalized class is independent of the fixed history and is
compatible with shifting the lifted arguments.

For any edge with physical functions $B,C$ define a linear relation
between its two spaces of classes. A pair belongs to it when it is
represented, with the normalization (4), by the two traces of a
holomorphic solution on the product of lifted punctured disks with
$$
 Z_{st}=-p B'(s)C'(t)Z,\qquad Z(s,s)=0.
 \tag{5}
$$
Take the diagonal on equal lifts. To read the classes one can fix
either argument at any point in its disk. Both projections of the
relation are onto. For example transport a representative to the
fixed value $C(o)$ by (4) and subtract its value at $o$. The diagonal
integral [formula (5) here](rational-maps-of-the-gap.md#1-estimates-for-passing-from-one-trace-to-another)
solves (5) from this trace. Ordered iteration continues the diagonal
derivative on every compact path of the simply connected cover, and
the integral with two moving endpoints gives the solution on the
product. Subtracting the constant did not change the class.

On every uncut edge the relation is the graph of a linear bijection.
Indeed an input in the zero class gives an output in the zero class
in either direction. The variation bound (4) of the same reference
costs at most a polynomial times
$\exp(C|w|^{-(j+l)/2})$ for endpoint orders $j,l$, with
$(j+l)/2<\beta$ since orders are integers. Linearity and the two
surjections now give the assertion.

Let $\mathcal L$ be the relation on the cut edge. At its two ends
use the subspaces
$$
 M_H=\{f:(f,0)\in\mathcal L\},\qquad
 M_V=\{g:(0,g)\in\mathcal L\}.
 \tag{6}
$$
Propagate these outwards along the two remaining half chains by the
bijections just obtained. There is a unique path to each vertex.
On **every** edge a pair in the relation has one class in its
designated subspace if and only if the other class is in its own.
At the cut this follows simply by subtracting $(f,0)$ from $(f,g)$,
or conversely. We never assumed that an arbitrary small trace on one
side of the cut stays small across it. All these subspaces are
invariant under deck shifts, by shifting both lifts of (5) together
and using (4).

## 2. The physical trace at the cut

Apply the annulus induction in
[Section 2 of the pole orbit proof](pole-orbits-of-the-gap-map.md#2-why-infinitely-many-reflected-points-cause-no-difficulty),
using membership in the designated subspace for the normalized
class in place of the growth bound there. We spell out why this
substitution applies to arbitrary paths.

* An auxiliary germ continues off a finite union of reflected copies
  of the original singular set (poles, exceptional compact set and infinity), with this
  membership at each tested vertex in its variable, on every
  determination. These finite unions leave punctured disks at all
  tested vertices. The horizontal tests use only $H_j$, the vertical
  ones only $V_j$. Every reflected test is among the opposite tests.
  The auxiliary germs form a vector space at each fixed coordinate.
  Compact changes of that coordinate transport membership by (4).
  Entire functions of the physical variable bounded by
  $C\exp(C\sqrt{1+|X|})$ or its vertical analogue represent zero.
* For diagonal continuation the two terminal traces come from (5).
  Indeed take the compact history in the common variable to a base
  near the puncture, then continue the diagonal integral there.
  Moving the fixed endpoints along the history simply transports
  their classes. Thus the equivalence following (6) applies in both
  directions. The same argument applies to differences of solutions.
  On taking both arguments around a loop the difference still
  satisfies (5). The difference between returning both arguments and
  just the varying one, when reading a trace, is an integral over the
  extra compact history with the Bessel kernel. It is entire of the
  preceding square-root growth in the varying physical coordinate.
* On the initial collar the physical traces are regular, and loop
  differences have that square-root growth by the logarithm in the
  Green formula. On reflecting a larger annulus, change the fixed
  coordinate to the rim, pass across its zero diagonal and undo the
  fixed change. The preceding two points preserve membership both
  for terminal determinations and for loop differences. At a switch
  between annuli compare the two histories by a common path in the
  overlap. The difference is auxiliary by the loop property and
  continues separately. As in the cited induction the paths can
  avoid the countable union of reflected sets of length zero, and a
  compact access uses only finitely many switches. Near its endpoint
  we intersect the finitely many terminal disks. This proves the
  claimed membership along the reachable physical path to $P$.

There the horizontal trace at a fixed $Y_b$ is
$$
 e^{\eta X+\sigma Y_b}+O(\exp(C\sqrt{|X|})),\quad X=B_0(w),
 \quad \eta=ik(d_1-i d_2)/2,\quad \sigma=ik(d_1+i d_2)/2,
 \tag{7}
$$
where $d_1,d_2$ here are the two components of $d$.
This is [the physical representation](pole-orbits-of-the-gap-map.md#3-comparing-with-the-physical-wave)
on bounded turns. Its normalized class is that of $e^{\eta X}$,
by applying (4) to the exact plane solution, $\eta\sigma=-p$.

Thus (6) gives a solution of (5) at the cut with this horizontal
class and zero vertical class. At both poles the physical coordinates
are valid on lifted exterior charts by inversion in the appropriate
root of the reciprocal. After translation to a large common base on
the diagonal the equation is $U_{XY}=-pU$ with $U(0,0)=0$ and
$$
 \begin{aligned}
 U(X,0)&=A_0(e^{\eta X}-1)+b(X),
 & |b(X)|&\le C e^{C |X|^{1-1/(4D)}},\\
 U(0,Y)&=h(Y),
 & |h(Y)|&\le C e^{C |Y|^\gamma},\qquad
 \gamma=\frac{D+E-1/2}{2E}.
 \end{aligned}
 \tag{8}
$$
Here $A_0\ne0$ by transport of the plane solution, and the estimates
are for large arguments on bounded turns. The solution vanishes on
a common parametrized curve with coordinate pole orders $D,E$.
We next exclude precisely these local data.

## 3. The two orders are equal

Use constant rescalings $x=cX$, $y=-pY/c$ so that $U_{xy}=U$
and $x/y\to1$ along the zero curve. This requires
$c^2=-p\lim Y/X$. Write $\lambda=\eta/c$.
The two errors in (8) are subexponential in their own coordinates.
The curve $x=x(y)$ has a convergent series in fractional powers of
$1/y$ after division by $y$.

First $|\lambda|\le1$. Suppose $|\lambda|>1$. Use the contour for
$A_0(e^{\lambda x}-1)$ with zero vertical data,
$$
 \frac{A_0}{2\pi i}\oint e^{t y+x/t}
                    \frac{\lambda t}{1-\lambda t}\frac{dt}{t},
 \qquad |t|<1/|\lambda|.
 \tag{9}
$$
Here the contour is a circle about zero. The formula follows by
multiplying the series. On enlarging to $|t|=1$ it gives the
plane solution plus a term bounded by
$C\exp(2|\Re y|+o(|y|))$, since $x=y+o(|y|)$.
The terms from the two small traces obey the same exponential
bound by the rectangle formula. Indeed
$J(z)=\sum_{m\ge0} z^m/(m!)^2$ satisfies
$|J(z)|\le\exp(2|\Re\sqrt z|)$ by its circle integral.
For $v$ on the straight terminal ray to $x$,
$(x-v)y=(1-u)xy$ with $0\le u\le1$ and similarly on the other
ray. Compact initial paths change the square root by $o(|y|)$
up to sign. Derivatives of the two small traces are subexponential
by (8). But $\lambda+1/\lambda\notin[-2,2]$ when $|\lambda|>1$.
Choose a lifted ray of $y$ with
$\Re((\lambda+1/\lambda)y)>2|\Re y|+\epsilon|y|$ for some
$\epsilon>0$, taking a signed imaginary ray for a nonreal
coefficient and a signed real ray otherwise. The plane term cannot
cancel, proving the bound.

Now apply the Gaussian argument of
[Section 3 for algebraic exterior levels](all-algebraic-exterior-levels.md#3-the-outer-curve-cannot-have-fractional-powers).
Here are the inputs and the final local implication, which does
not require a second zero curve. Choose the translated base on the
desired lift sufficiently far out so the positive terminal rays
stay in the charts. In those coordinates let
$R=2\sqrt{xy}$ and $q=\tfrac12\log(x/y)\to0$. If $\lambda\ne1$,
the analytic amplitude at $t=1$ is
$$
 M(t)=\int_0^\infty e^{-tv}h_1'(v)\,dv+
      \int_0^\infty e^{-v/t}b_1'(v)\,dv+
      \frac{A_0\lambda t}{1-\lambda t}.
$$
Here $h_1,b_1$ are the rescaled errors in (8). The first two
terms continue by rotation on the log cover of $t\ne0$, so the
pole at $1/\lambda$ makes $M$ nonzero as a germ. The two bounds
needed to pass to the Gaussian integral (12) in the reference
follow from (8), with any fixed positive exponential rate less
than one on the two narrow sectors. For the plane term use (9).
Thus the simple Hermite roots in that calculation give either an
ordinary convergent series in $1/R$ for $q$ or
$q=b_* R^{-1/2}+O(R^{-1})$ with $b_*$ real and nonzero.

If $\lambda\ne\pm1$, the opposite determination, reached by a
half turn and changing both signs, gives the same alternatives.
A nonzero $b_*$ would become purely imaginary. Translations only
affect $q$ by $O(R^{-1})$ and preserve the property of admitting
an ordinary series. Hence $x=y+\delta(1/y)$ with $\delta$
holomorphic at zero, by inversion. In this case
[the ordinary Laurent calculation](rational-maps-of-the-gap.md#2-passing-a-simple-pole-in-both-coordinates)
takes a subexponential trace to a subexponential trace. It applies
in the physical coordinates on the lifts, as in Section 1 of the
pole orbit proof. This contradicts (8) on a ray of growth.

If $\lambda=\pm1$, take the sign giving $\lambda=1$. The other
determination has $\lambda=-1$, so on the chosen one
$q=i b_*R^{-1/2}+O(R^{-1})$ for real $b_*$, now allowing zero.
The two small traces contribute $O(e^R/\sqrt R)$ along $R>0$.
By formula (15) of the Gaussian argument, (9) divided by $A_0 e^R$
has limit
$$
 \frac1{\sqrt{2\pi}}\int_0^\infty e^{-v^2/2+i b_*v}\,dv ,
$$
whose real part is $\tfrac12 e^{-b_*^2/2}>0$. This again precludes
a zero.

## 4. The opposite order is larger

Suppose $E>D$. Use the
[unequal order calculation](../scratchpad2/unequal-track-laplace-test.md)
with its $Y,Z$ equal to our $X,Y$, respectively, and its
$\lambda=p$. We detail the changes because the second exponent
in (8) can exceed $1/2$. The transform is
$$
 \mathcal H(\zeta)=
   \int_0^\infty e^{-\zeta v}\,\partial_X U(v,0)\,dv+
   \int_0^\infty e^{p v/\zeta}\,h'(v)\,dv .
 \tag{10}
$$
Use compact accesses and terminal rays with strictly decaying
exponents. Start at large $|\zeta|$. The errors continue on the
log cover of $\zeta\ne0$ by rotation since both powers in (8) are
less than one. The plane term gives $A_0\eta/(\zeta-\eta)$, so
(10) cannot vanish identically.

Take $R=2\sqrt{-pXY}$ asymptotically positive on a ray of $w$,
$s=R/(2X)$, $r=|s|$, and $K_*=|R|$ at its center point. Then
$$
 K_*\asymp r^\kappa,\quad
 \kappa=\frac{E+D}{E-D},\qquad
 b_*=\max\{1,\gamma/(1-\gamma)\}<\kappa .
 \tag{11}
$$
Indeed $\gamma<(D+E)/(2E)$. On bounded lifted sectors
$\log|\mathcal H(\zeta)|\le C r^{b_*}$ for $|\zeta|\asymp r$.
The compact accesses cost $O(r)$ in the logarithm, and on the
second ray maximize $C|v|^\gamma-c|v|/r$. In a fixed small disk
of $\xi=\log s$ about its central value the curve is analytic in
$\xi$ with $|R|\asymp K_*$, $|\arg R|<1/10$, since
$d\log s/d\log w\to-(E-D)/2$.

Equation (7) of the unequal order calculation follows unchanged,
with $A(\xi)=\mathcal H(e^\xi)$. In fact the costs of the two traces
on the terminal segments are $O(1+|X|+|Y|^\gamma)=o(K_*)$
by (8). Extending them from the endpoints to real multiples
$u\ge1$ costs at most $u$ times this bound against decay
$\exp(-c K_*u)$ in the central angular interval. The omitted
angles have the same strict loss as in that proof.

For clarity, take $N=\lfloor r^{b_*}\rfloor$ in Sections 3 and 4
of the calculation. The analytic amplitude is bounded by
$\exp(CN)$ on the fixed disks, and $K_*/N\to\infty$ by a power.
The Taylor remainder after Gaussian integration is therefore
bounded by $\exp(CN)(CN/K_*)^N$ plus an exponentially small tail
in $K_*$. Its coefficients still satisfy the exact recurrence
$$
 2(j+1)a_{j+1}=((j+1/2)^2-\partial_\xi^2)a_j .
$$
The last coefficient in the differential equation has the same
bound, with a changed $C$. Thus (8) and (10) in that proof have
errors $\le\exp(-cN\log(K_*/N))$. In its inequality (11) the
$N$ nested disks cost $CN/K_*$ at the endpoint and
$CN^2/K_*$ under the integration in the auxiliary variable.
The ordered integrations bound the final remainder by
$(2CN/K_*)^N\exp(O(N))$ and amplify the source errors by at most
$\exp(O(N))$. This proves
$$
           |\mathcal H(s)|\le \exp(-c' r^{b_*}\log r)
$$
on a fixed smaller disk in $\log s$. Its centers cover all large
moduli and converge in argument. Three circles on a finite chain
of overlapping disks extends this bound, with smaller $c'$, to
each bounded interval of lifted angles, using the upper bound
$\exp(Cr^{b_*})$ throughout.

For example take $\Re\zeta>L$ sufficiently far right. The function
is bounded there and decays at least as fast as
$\exp(-c|\zeta|\log|\zeta|)$ uniformly up to the boundary.
If nonzero, map the disk to this half-plane sending zero to a
point where the function does not vanish. Jensen's inequality gives
a uniform bound on the integrals of the negative log modulus
over concentric circles since the positive part is bounded.
Fatou's lemma on approaching the unit circle contradicts the
boundary decay, as the boundary measure is comparable to
$dt/(1+t^2)$ on $L+it$. This contradicts the pole of (10) and
completes the proof of (1).

## 5. A family and the scope of the result

Take $a=1/2$, any integer $m\ge2$, and
$$
 F(t)=\frac{10t}{10-t}
       +10^{-m-2}\left(\frac1{(t-10)^2}+
                         \frac1{(t-1/10)^m}\right).
$$
On $0.49\le|t|,|u|\le1.01$ the first divided difference has
modulus at least $100/(11.01)^2$. The perturbation costs at most
$10^{-m-2}(2/8.99^3+m/0.39^{m+1})<0.01$, decreasing for $m\ge2$.
Thus the collar is univalent, and the homotopy turning on the
perturbation preserves the nesting. The two poles are paired under
the outer reflection. For $m>2$ the old order sum is too large.
For $m=2$ put $\epsilon=10^{-4}$. The two principal parts at
$t=10$ have coefficients of $(t-10)^{-2},(t-10)^{-1}$ equal to
$(\epsilon,-100)$ for $F(t)$ and
$(10^4\epsilon,2000\epsilon)$ for $F^\#(1/t)$. They are not
proportional, so the ordinary Laurent exception also fails.

**What worked.** Keeping the relation between both traces allows
arbitrarily many passages over one exceptional edge. The larger
order on its far side can have a larger error exponent. The
choice of truncation in (11) accommodates this extra growth.
The [checks](check_exceptional_reflected_pair.py) test the
exponents, the family and the algebra of returning across an edge.

**Where this stops.** With several exceptional edges, sums of
traces coming from different edges may contribute to the same
physical trace. The subtraction in (6) alone does not exclude
this. The argument requires continuation of a common gap map and
does not settle general two-wave uniqueness.
