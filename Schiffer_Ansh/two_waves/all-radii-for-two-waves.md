# Two nonopposite waves remove the exceptional layer radii

Take the plane at $k=1$. Use the two obstacles
$K_n\cup A_n,\ W_n\cup A_n$, with $K_n,W_n$ converging to
concentric disks as in (2) of [the moving wall result](exposed-walls-near-the-crossing.md).
Allow **any** fixed radii $0<a<b<c$ for now. The common material is in

$$
              c-\epsilon_n\le |x|\le c+\epsilon_n,\qquad
              \epsilon_n\downarrow0 .
$$

Both obstacles must be admissible, with the common material disjoint
from the central solids. Use the full complex far field for each
prescribed incidence.

**Theorem 1.** For $a,b$ at the
[order 1 and 20 crossing](two-prescribed-annulus.md), take any
two prescribed directions $d_1\ne\pm d_2$. For **every** $c>b$
the patterns cannot agree at both incidences for infinitely many
$n$ in either of the following cases.

* A radial segment across the layer has clearance $w_n$ from
  the material, with $\epsilon_n^2/w_n\to0$, as in (3) of
  [the passage result](a-thin-layer-with-one-opening.md).
* The material is a row of equal disks of radius $\epsilon_n$
  centered on the circle of radius $c$, with any positive gaps.
  The more general local disk condition of
  [the row theorem](equal-disks-in-a-thin-layer.md) also suffices.

There is no restriction on how quickly either central wall tends
to its circle. The two incident directions stay fixed as $n$ varies.

**Theorem 2.** For general radii let $E$ be the real Dirichlet
eigenspace at eigenvalue 1 in $a<r<b$, taken as zero if 1 is
absent. Each element continues to $r>0$. Define

$$
       E_0=\{v\in E:v(c,\cdot)=0\},\qquad t=\dim_{\mathbb R} E_0 .
$$

The exclusions above hold for any $N$ fixed directions, distinct
up to sign, provided

$$
                             2N\ge t+2 .                         \tag{1}
$$

In fact without any passage assumption, along a sequence of matches
there must be a real combination of the $2N$ measured total field
parts, with Euclidean coefficient norm one, whose gap norm is
at most $\exp(-\gamma/\epsilon_n)$ for some fixed $\gamma>0$
and all large $n$. The coefficients can vary with $n$.

Separation of variables shows every member of $E$ is a finite
angular sum. Only orders $m$ with $m^2/b^2<1$ can occur by the
energy identity, and the radial equation continues to every
positive radius. In Theorem 1 the two double angular orders
cannot both vanish at a third radius by the
[integer certificate and tail estimate](no-third-circle.md).
Thus $t\le2$, so Theorem 2 implies Theorem 1.

## 1. Which real fields stay small in the gap?

Assume a matching sequence. Write $U_{j,n}$ for the smaller
obstacle's total field at $d_j$ and

$$
     v_n(s)=\Re\sum_{j=1}^N s_j U_{j,n},\qquad s\in\mathbb C^N
                     \simeq\mathbb R^{2N}.
$$

Use the real Euclidean structure on these coefficients. All the
fields vanish on the boundaries of $K_n$ and $W_n$ by the same
Rellich argument as in [the moving wall proof](exposed-walls-near-the-crossing.md).
Let $\Omega_n=\operatorname{int} W_n\setminus K_n$ and use
$\|\cdot\|_n$ for the $L^2(\Omega_n)$ norm.

Here are the compactness facts used below.

1. If the real fields have bounded gap norms, then after extraction
   they converge locally smoothly in $a<r<c$ to continuations of
   elements of $E$. On extending just the gap restrictions by zero
   they converge strongly in $L^2$ to those elements on $a<r<b$
   extended by zero. Indeed the gradient norms on the gap equal
   the gap norms. The disk inclusions, weak $H^1$ compactness and
   strong $L^2$ compactness give the Dirichlet eigenfunction
   limit. Interior estimates followed by
   [uniform doubling](planar-doubling-along-fluid-paths.md)
   give convergence in the larger fixed open annulus. Doubling
   applies to arbitrary changing coefficients since the directions
   are distinct up to sign. For fixed small $l>0$ it also gives
   a uniform bound $C(c-\epsilon_n-r)^{-P}$ for $c-l<r<c-\epsilon_n$
   by the radial chain in (5) of the passage proof.
2. For bounded coefficients the fields converge along a subsequence
   locally smoothly on $r>c$. This uses the
   [exterior bound](unrestricted-planar-enclosure.md) and doubling
   from outside, applied to the individual incident waves. The limit
   for every nonzero limiting coefficient vector is nonzero. Its
   incident part is a nonzero real sum of distinct exponentials,
   and its remaining part decays. A nonzero exponential sum cannot
   decay, by averaging its squared modulus on a ray with distinct
   projected frequencies.
3. If both bounds hold, the limits have the same trace on $r=c$.
   Bounds on the fixed circles $c\pm l$ imply a uniform bound
   between them by comparison for the modulus with a multiple
   of $\cos(2(r-c))$, taking $l$ small. Across the material the
   zero extension of the modulus satisfies $(\Delta+1)|v|\ge0$.
   The equation tested against the field times a squared cutoff
   gives a uniform local $H^1$ bound for the zero extensions, hence
   equality of traces. The exterior limit is smooth up to the
   circle since the trace is a trigonometric polynomial.
   Also for two such sequences $v,w$, the radial component of
   $v\nabla w-w\nabla v$ agrees across the circle in the limit.
   Indeed the extended currents are divergence free by the zero
   boundary data and converge distributionally by local strong
   $L^2$ and weak $H^1$ convergence. This argument permits real
   as well as complex fields with both bounds.

Choose two orthonormal coefficient vectors $s_{1,n},s_{2,n}$ so that
$v_{i,n}=v_n(s_{i,n})$ is orthogonal in the gap to $E_0$ extended
by zero from $a<r<b$. This costs at most $t$ real equations, so is
possible by (1). Pass to convergent vectors with limits $s_1,s_2$.
First, both gap norms are bounded. Otherwise dividing by a diverging
norm would give an element of $E$ of unit norm, orthogonal to
$E_0$, whose trace at $c$ is zero since its exterior limit vanishes.
This is impossible.

We claim that in fact

$$
                       H_n=\max_{i=1,2}\|v_{i,n}\|_n\to0.        \tag{2}
$$

To prove this, take a subsequence where it allegedly fails and
extract limits as above. There are two possibilities.

* If any one of the original $2N$ real fields has gap norm
  tending to infinity on a further subsequence, divide it by
  this norm. Its limit is a unit member $w$ of $E_0$ inside
  and zero outside. Using fact 3 with each selected field shows
  that its limiting trace times $\partial_r w(c,\cdot)$ is zero.
  The derivative is a nonzero trigonometric polynomial by radial
  uniqueness. Thus the selected traces vanish.
* Otherwise all the original fields have bounded gap norms.
  Apply fact 3 to each complex total field and its conjugate.
  With limiting trace $f$, the inner radial derivative is a
  trigonometric polynomial. The exterior derivative is the
  derivative $g$ for the incident wave on the disk of radius $c$
  plus a trigonometric polynomial, by outgoing continuation of
  the finite trace. Thus $\bar f g-f\bar g$ is a trigonometric
  polynomial. By (6) of [the passage proof](a-thin-layer-with-one-opening.md)
  this forces $f=0$ for each incident wave. Again both selected
  traces vanish.

Both inner limits are therefore in $E_0$ and orthogonal to it.
Strong convergence proves (2).

Divide both selected fields by $H_n>0$ and extract their inner
limits. Their traces $p_1,p_2$ at $c$ are real trigonometric
polynomials, at least one nonzero, since one limit has unit
gap norm and both are orthogonal to $E_0$. Write $G_i$ for the
radial derivative at $c$ of the **unscaled exterior limit** of
$v_{i,n}$. Its trace there is zero.

## 2. The exterior derivatives keep the incident directions

A real part of an outgoing field need not be outgoing. We do
not use the outgoing disk formula on the selected real fields.
For a limiting coefficient vector $s$ in the real span of $s_1,s_2$
let $G(s)$ denote the corresponding combination of $G_1,G_2$.
We show that for trigonometric polynomials $q_1,q_2$,

$$
              q_1 G_1+q_2 G_2=0
                 \quad\Longrightarrow\quad q_1=q_2=0 .           \tag{3}
$$

In angular order $m\ge0$ the real exterior limit has coefficient

$$
 \begin{aligned}
  &B_m(s)J_m(r)+A_m H_m^{(1)}(r)+C_m H_m^{(2)}(r),\\
  &B_m(s)=\tfrac12 i^m\sum_{j=1}^N
               (s_j z_j^m+\overline{s_j}(-z_j)^m),\qquad
                       z_j=\exp(-i\arg d_j).
 \end{aligned}
$$

Here $A_m,C_m\to0$ because the complex outgoing corrections
and their conjugates converge smoothly on each fixed exterior
circle, and the Hankel functions there grow in modulus at large
order. The zero trace eliminates $A_m$ and the Wronskian gives

$$
            G(s)_m=-\frac{2i}{\pi c H_m^{(1)}(c)}
                                  (B_m(s)+2C_m).                \tag{4}
$$

In particular $G(s)$ is real analytic by the factorial decay
of the coefficients and reality. In a nontrivial identity on the
left of (3), let $k$ be the largest exponent present among the
two polynomials, and $\xi_i$ their coefficients at $k$. Take
coefficient $m+k$ and divide by $-i\,i^m/(\pi c H_m^{(1)}(c))$.
Every shift from a lower exponent tends to zero since
$H_m^{(1)}(c)/H_{m+j}^{(1)}(c)\to0$ for fixed $j>0$. By (4),

$$
 \sum_{j=1}^N\sum_{i=1}^2 \xi_i
        ((s_i)_j z_j^m+\overline{(s_i)_j}(-z_j)^m)=o(1).
$$

The $2N$ bases are distinct on the unit circle. Multiplication by
each conjugate base to power $m$ and Cesàro averaging therefore
gives $\sum_i\xi_i s_i=\sum_i\xi_i\overline{s_i}=0$.
The real and imaginary parts of the $\xi_i$ separately give
real dependences on $s_1,s_2$. This contradicts orthonormality.
This proves (3).

## 3. Comparing signs for the two selected real solutions

We show that if $\epsilon_n\log(1/H_n)\to0$ along a subsequence,
or if the local disk condition holds, then

$$
                              p_1 G_2-p_2 G_1=0.                 \tag{5}
$$

This contradicts (3). Take an arbitrary fixed real combination
$v_n$ of the two selected solutions, with corresponding $p,G$
and unscaled exterior limit $u^+$. We may assume the combination
is nontrivial. The selected fields divided by $H_n$ have bounded
gap norms so fact 1 applies. Set $\delta_n=\epsilon_n+H_n^{1/(P+1)}$.
Section 3 of [the passage proof](a-thin-layer-with-one-opening.md)
up through (9) gives

$$
             \max_{|r-c|\le\epsilon_n}|v_n|\le C\delta_n .        \tag{6}
$$

Indeed $v_n$ is uniformly bounded on the fixed annulus by fact 3,
its inner limit is zero and $u^+$ has zero trace. At a maximum
$M_n$ in the layer use a disk of radius $\eta M_n$ for small
fixed $\eta$. Unless $M_n=O(\epsilon_n)$ a fixed fraction of
that disk is far enough inside to have the better bound
$C H_n(\eta M_n)^{-P}$ by fact 1, while the rest has bound
$M_n+C\eta M_n$ by radial comparison from the edges of the
layer. The mean inequality gives (6).

There is one change from the passage proof. Since $v_n-u^+$
need not be outgoing, on the outer side we use

$$
     |v_n-u^+|\le C\delta_n+o(1)(r-c),
              \qquad c+\epsilon_n\le r\le c+l/2 .               \tag{7}
$$

On the inner endpoint circle the bound is $C\delta_n$ by (6).
On the outer endpoint it is $o(1)$ by compact convergence.
Use comparison for the modulus with a multiple of
$\delta_n\cos(2(r-c))$ plus a nonnegative $o(1)$ multiple of
$2t/l_0-t^2/l_0^2$ for $t=r-c-\epsilon_n$ and $l_0=l/2-\epsilon_n$.
Both are supersolutions for small $l$.

In a compact angular interval where $G$ is strictly positive,
(7) implies $v_n>0$ from $c+D\delta_n$ to a fixed small distance
outside $c$ for a sufficiently large $D$. If
$\epsilon_n\log(1/H_n)\to0$, the three bounds (11) of the
passage proof apply to $(-v_n/H_n)_+$ with $H_n$ in place of
$h_n$. The first is the sign just proved, the second follows
from fact 1, and the last from the unscaled uniform bound.
The averaging argument there gives a uniform local bound across
the circle and then $p\ge0$ on that interval. In particular this
step works when $p$ is identically zero.

For the local disk condition we only need consider the remaining
case $H_n\le\exp(-\gamma/\epsilon_n)$ on a subsequence. Then
$\delta_n=O(\epsilon_n)$. Inside the interval of dense disk
centers use the same sign test. Equations (6), (7) give the two
bounds needed in [the disk tip proof](equal-disks-in-a-thin-layer.md),
namely $|v_n|\le C\epsilon_n$ in each fixed multiple of the
layer thickness around $c$ and $v_n\ge\epsilon_n$ near the
outer level $c+D\epsilon_n$ on the positive angular interval.
For the first bound on the inner side use radial comparison
as for (6). The inner tip estimate uses only fact 1 for $v_n/H_n$
and uniform doubling. Thus (2) of that proof holds with
$v_n/H_n$ at the inner tip and $v_n$ at the outer tip. Its
sector comparison and averaging give $p\ge0$ wherever $G>0$
in the interval of dense centers.

Since this implication holds for every real combination, the
vectors $(p_1,p_2)$ and $(G_1,G_2)$ are collinear at each such
angle. At a zero of the latter vector the determinant is zero
anyway. Real analyticity extends (5) from an interval to the full
circle. This proves the contradiction.

Finally, if the asserted exponential upper bound for the minimum
over unit coefficients failed, along a subsequence this minimum
would be greater than $\exp(-o(1)/\epsilon_n)$. So would $H_n$,
contradicting (2) and the preceding comparison. With a straight
passage the chain of disks in Section 5 of the passage proof
applies to any sequence of unit coefficient vectors after extraction.
The exterior limit is nonzero by fact 2. Hence the minimum gap
norm cannot be exponentially small under the stated clearance
condition. This proves both theorems.

[Checks](check_all_radii.py) test the Wronskian and the real
coefficient calculation including a failure of injectivity for
opposite directions.

**What worked.** One may remove the radially vanishing modes in
the gap by choosing real combinations after assuming equality.
No further incident directions are used. Although a real combination
loses the outgoing condition, the additional incoming coefficient
in (4) tends to zero.

**Where this stops.** The proof of (3) uses distinctness even
after adjoining all opposite directions. When the two prescribed
directions are opposite, a real combination may have zero incident
part. The material here is confined to a shrinking circular layer,
and the limiting central walls are circles.
