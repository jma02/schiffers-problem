# A quadratic crossing bound and a near circle for every real phase

Fix a planar sound-soft obstacle $D\subset B_R(o)$ of class $C^2$
with connected exterior and any finite number of material components.
Let $U$ be its total field for one plane wave at $k>0$. Write
$S=\max(1,kR)$. There are absolute constants $B,C$ with the
following properties.

**Theorem 1.** For every $|c|=1$ put $f=\Re(cU)$. On some circle
centered at $o$ of radius between $BS/k$ and $2BS/k$, the function
$f$ has at most $CS^2$ zeros, counted with multiplicity. The circle
can depend on the phase. In the fluid inside $B_{BS/k}(o)$,
$$
       \sum_{f(x)=0,\ \nabla f(x)=0}(\operatorname{ord}_x f-1)
                         \le CS^2.                               \tag{1}
$$

**Corollary 2.** Select distinct exposed transverse crossings of
$\partial D$ with the walls of any competitors matching the same
full complex pattern, allowing a different competitor at each point.
Here exposed means on the frontier of the unbounded common exterior
of that pair. Write each angle as $p_x\pi/q_x$ in lowest terms,
and let $b_A=\sum_{x\in\partial A}(q_x-1)$ for each material
component $A$ of $D$. Then
$$
         \sum_A(b_A-2)_+\le CS^2,\qquad
                       \sum_{q_x\ge4} q_x\le CS^2.               \tag{2}
$$
If $D$ has connected material, or if each selected competitor has
connected joint exterior with $D$, then
$$
                           \sum_x q_x\le CS^2 .                   \tag{3}
$$
All estimates apply in particular to two prescribed waves, including
opposite directions. These are bounds on the union of points, with
each point used only once, as in the
[earlier count with exponent four](arbitrary-component-crossing-bound.md).

The main issue is that on circles of radius comparable to $S$ after
scaling, the available absolute upper bound on the scattered field
can be as large as $\exp(C S^2\log(2S))$. We estimate a complex
angular trace relative to the size of the **same real phase**
on a real annulus. The logarithm in the absolute estimate will
only be used to discard a tail.

## 1. A preliminary lower bound

Take $o=0$, $k=1$, absorbing the incident phase at $o$ into $c$.
With $\alpha$ the incident angle, write
$$
 U=e^{id\cdot x}+\sum_{l\in\mathbb Z} a_l H_{|l|}^{(1)}(r)e^{il\theta},
 \qquad
                  \sum_l |a_l|^2\le C S^2.                        \tag{4}
$$
This is [the planar flux estimate (4)](current-and-two-wave-lists.md)
using Jonathan Ma's [angular estimate](../../finite-list/one_wave_native.tex#L895).
For $h=|l|$ put
$$
 b_l=e^{-il\alpha}\Re(c i^h),\qquad
 A_l=b_l+\bar c\,\bar a_{-l},\qquad
 D_l=(c a_l-\bar c\,\bar a_{-l})/2.
$$
The $l$th angular coefficient of $f$ is
$$
 \begin{aligned}
 f_l(r)&=A_l J_h(r)+D_l H_h^{(1)}(r)\\
       &=\tfrac12(b_l+c a_l)H_h^{(1)}(r)
          +\tfrac12(b_l+\bar c\,\bar a_{-l})H_h^{(2)}(r).          \tag{5}
 \end{aligned}
$$
Thus $|A_l|\le C S$. The regular series with coefficients $A_l$
converges on the whole plane.

Let $B\ge 100$ be a sufficiently large absolute constant to be
fixed below and put $M=\sup_{BS\le r\le2BS}|f|$. One parity of
positive $l$ has $|b_l|\ge1/\sqrt2$. By (4) some $l$ of that
parity with $l\le C_1 S^2$ has $|a_l|\le1/4$. At $r=3BS/2$
the Wronskian of $f_l$ with $H_l^{(2)}$ therefore has modulus at
least $c_1/r$ by the second line of (5) and the
[Hankel Wronskian](https://dlmf.nist.gov/10.5.E5).
The two coefficients $|f_l|,|f_l'|$ there are at most $C M$
by the interior gradient estimate on unit disks. The order
recurrence, starting with bounded Hankel functions at orders
zero and one, bounds $|H_l^{(2)}|+|(H_l^{(2)})'|$ by
$\exp(C(l+1)\log(2+l))$. Hence
$$
                       M\ge e^{-C_B S^2\log(2S)}.                 \tag{6}
$$

## 2. A relative bound near the reporting circle

Use the auxiliary circle of radius $c_0=64S$ and take
$N=\lceil L S^2\rceil$ with a fixed large $L$ depending on $B$,
at least large enough for $N\ge16\lceil c_0^2\rceil$.
For $h\le N$ propagate $f_l$ itself, retaining cancellation
between the terms of (5). More precisely
$$
 \max_{2S\le r\le2BS}(|f_l|+|f_l'|)\le e^{C_B(S+h)} M.             \tag{7}
$$
In the variable $\tau=\log r$, use the vector
$(f_l,\partial_\tau f_l/(h+2BS))$. Its first order equation
has entries $0,h+2BS,(h^2-r^2)/(h+2BS),0$ by the Bessel
equation. The interval length is at most $\log B$, and the
initial vector at $3BS/2$ is bounded by $C M$ as before.
Gronwall's inequality proves (7), including the polynomial
cost of returning to $f_l'$.

For $h>N$ the **regular** terms of (5) satisfy
$$
   \sum_{|l|>N} |A_l| e^{4\pi h}
         \sup_{2S\le r\le2BS}\left((1+h)|J_h(r)|+|J_h'(r)|\right)
                          \le M .                                \tag{8}
$$
Indeed by the Bessel series, derivative recurrence and $|A_l|\le CS$,
each summand is at most $(C_B' S/h)^h$ after enlarging $C_B'$.
Here one may use $|J_h(r)|\le(r/2)^h e^{r^2/(4(h+1))}/h!$.
For sufficiently large $L$, $C_B' S/h\le1/(4S)$ and the sum
is smaller than the right side of (6). We choose $B$ first, then
$L$. No estimate below requires $B$ to depend on $L$.

We need the **outgoing** terms of high order relative to $M$ as
well. On the annulus $2S\le r\le c_0$ use
$$
 Z=\sum_{h\le N} f_l(r)e^{il\theta}+
   \sum_{h>N}\left(A_l J_h(r)+D_l H_h^{(1)}(c_0)
                \frac{J_h(r)}{J_h(c_0)}\right)e^{il\theta}.
$$
Both sums use $l\in\mathbb Z$, $h=|l|$. With the radial cutoff
$\chi$ from zero to one between $2S$ and $3S$ in
[Appendix A](../../finite-list/one_wave_native.tex#L895),
$v=f-\chi Z$ has zero Dirichlet values on $D$ and the circle $c_0$.
Let $q_l$ be the coefficients of $\partial_r v$ on that circle
and $E=\|2\nabla\chi\cdot\nabla Z+Z\Delta\chi\|_2$. These are
exactly the hypotheses of the normal derivative estimate in that
appendix. In particular $q_l=0$ through order $N$, since each
low mode is subtracted in full. The proof using sign domains,
low moments and polynomial division gives
$$
 |q_l|\le2^{2\lceil c_0^2\rceil+h+4}E,\qquad
         D_l=\frac{\pi c_0}{2i} J_h(c_0)q_l\qquad (h>N).           \tag{9}
$$
For the second identity use the Wronskian in (5). The sign argument
needs only the first $16\lceil c_0^2\rceil$ vanishing orders.
Increasing $N$ leaves its bound on the sign changes unchanged.
The high correction containing $D_l$ contributes at most $E/2$
to the forcing norm by the same absorption estimate as in
[Section 4 of the direction count](quadratic-prescribed-directions.md).
Indeed the geometric sum in that estimate only decreases when
its starting index increases. The other contributions are bounded
by $e^{C_{B,L}S^2} M$ by (7)–(8), the cutoff derivative bounds
and the area of the collar. Consequently
$$
                         E\le e^{C_{B,L} S^2} M.                 \tag{10}
$$
The real field in this proof need not be outgoing. Those parts
of its incoming data that occur in the regular terms $A_l J_h$
are explicitly included in $Z$.

## 3. The angular zero count

At every radius $BS\le r\le 2BS$, extend the angle to
$|\Im\theta|\le4\pi$. The terms in (7) cost at most
$e^{C_{B,L}S^2}M$ in total even after multiplication by
$e^{4\pi N}$. The regular tail is handled by (8). For the
outgoing tail use (9), $|J_h(c_0)|\le(C S/h)^h$ and the Hankel
order recurrence giving $|H_h^{(1)}(r)|\le C(1+2h/r)^h$.
This gives
$$
  e^{4\pi h}|D_l H_h^{(1)}(r)|
       \le e^{C S^2} E\, [C'(S/h+S/r)]^h \quad(h>N),              \tag{11}
$$
with $C'$ independent of $B,L$. Choose $B$ and then $L$
sufficiently large that the bracket is below $1/2$.
By (10) we have a holomorphic angular trace bounded by
$e^{C_{B,L}S^2} M$ throughout the strip.

Choose the real point of maximum modulus $M$ in the annulus,
or an interior point with modulus at least $M/2$. Center Jensen's
zero count in the angle variable there. The disk of radius $2\pi$
contains a full real period and the disk of radius $3\pi$ lies
in the strip. Thus the number of zeros on that circle counted
with multiplicity is at most
$$
                 (C_{B,L} S^2+\log 2)/\log(3/2).
$$
The constants are now absolute. This proves the circle assertion.

For (1)–(3) use [the planar graph count in Sections 2–3](arbitrary-component-crossing-bound.md).
For precision, use finite selections first. Every connected sign
domain reached by one of the selected spokes either stays inside
the chosen circle, at cost of at least $\pi j_{0,1}^2$ in area,
or meets a nonzero arc of its trace. In the first case use
Faber–Krahn after truncation away from zero. In the second case
different domains use different arcs. There are at most $CS^2$
domains of these two kinds in total, since the circle encloses
area at most $4\pi B^2 S^2$. The graph construction gives
alternating degrees $2\operatorname{ord}_x f$ at interior singular
zeros and at least $b_A$ on each retained material component with
$b_A>2$. Indeed the real order at a crossing is a positive
multiple of $q_x$ by analytic continuation and the leading
harmonic term. The sum of degrees minus two per retained vertex
is at most twice the domain count by planarity and alternation.
This proves (1) and the first inequality in (2). The second
follows from $q\le4(q-3)$ for $q\ge4$, summing on each component
with such a point. For (3) with connected joint exteriors each
material component carrying a selected crossing contains a region
of disagreement with a Dirichlet eigenfunction at one. Its area
is at least $\pi j_{0,1}^2$, so there are at most $C S^2$ such
components and the two units per component are absorbed. With
connected reference material one adds only two units. The bounds
are uniform over the finite selections. $\square$

**What worked.** Subtracting the full low-order radial solutions
keeps their size relative to the real annulus. This permits a fixed
complex angle strip on circles of radius $O(S)$ and replaces
the fourth power by the second. The [checks](check_quadratic_crossing_count.py)
test the phase split, scaled radial equation and counting constants.

**Where this stops.** In (2) a material component supporting just
one right-angle crossing can still contribute zero. The estimate
also permits strictly nested competitors, which have no crossings.
