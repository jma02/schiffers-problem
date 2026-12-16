# A thin layer of arbitrary common material with one opening

Consider the plane at $k=1$, with one fixed incident direction $d$.
Use the radii $a,b$ and radial factors $Z_1,Z_{20}$ of
[the four-dimensional annulus](two-prescribed-annulus.md).
Let $K_n,W_n$ satisfy the two disk inclusions (2) of
[the moving wall result](exposed-walls-near-the-crossing.md).
Take arbitrary common material $A_n$ such that both
$K_n\cup A_n$ and $W_n\cup A_n$ are admissible sound-soft obstacles.

**Theorem.** Suppose for a fixed $c>b$,

$$
 A_n\subset\{x:\big||x|-c\big|\le\epsilon_n\},\quad
 \epsilon_n\downarrow0,\qquad Z_1(c)Z_{20}(c)\ne0 .                \tag{1}
$$

The thickness parameter here need not be the error parameter
in the two disk inclusions. If the two full complex far fields
agree along this sequence, then the total field $U_n$ of the
smaller obstacle satisfies, with
$\Omega_n=\operatorname{int}W_n\setminus K_n$,

$$
 h_n=\|U_n\|_{L^2(\Omega_n)}\longrightarrow0,\qquad
              \liminf_n\epsilon_n\log(1/h_n)>0 .                 \tag{2}
$$

On compact subsets of $r>c$ the total fields converge to the
total field of the sound-soft disk of radius $c$. In particular
matching is impossible for all sufficiently large $n$ if there
is even one radial segment crossing the layer with clearance
$w_n$ from the common material, where

$$
       \epsilon_n^2/w_n\longrightarrow0 .                        \tag{3}
$$

Here the segment runs from $c-\epsilon_n$ to $c+\epsilon_n$
at one angle which may depend on $n$. Clearance means Euclidean
distance at least $w_n$ at every point. No size, number, shape,
spacing or capacity assumptions on the other parts of the layer
are needed. No boundary graph of any fixed length has to survive.
One direction suffices, so the exclusion includes every prescribed
pair, even opposite directions.

## 1. The interior limit and a property of the disk

Suppose the fields match. Then $U_n$ vanishes on both central
walls by Rellich uniqueness. The number $h_n$ is positive by
continuation. Set $V_n=U_n/h_n$. By the orthonormalization argument
for [the moving wall result](exposed-walls-near-the-crossing.md),
applied to one complex field of unit norm, every subsequence has
a further subsequence with

$$
 V_n\longrightarrow V=\sum_{m=\pm1,\pm20}
                       v_m Z_{|m|}(r)e^{im\theta},
               \qquad a<r<c,                                   \tag{4}
$$

smoothly on compact sets, with unit norm in $a<r<b$. Indeed
extension by zero from $\Omega_n$ gives a bounded sequence in
$H^1_0$ of a fixed disk, with a strong $L^2$ limit. It has zero
trace at $a,b$ and solves the equation in between. For the
original fields, [uniform doubling](planar-doubling-along-fluid-paths.md)
propagates convergence throughout the fixed open region $a<r<c$.
In particular $p(\theta)=V(c,\theta)$ is a **nonzero** trigonometric
polynomial by (1). We will also use

$$
      |V_n(r,\theta)|\le C(c-\epsilon_n-r)^{-P}
                 \qquad(c-l<r<c-\epsilon_n) .                   \tag{5}
$$

Take $l>0$ small compared with $c-b$ and 1. This follows by
chaining disks toward the circle $c-\epsilon_n$, with step and
radius a fixed small fraction of the remaining distance, as in
Section 4 of the doubling proof. We can increase $P$ to have
$P\ge1$.

Let $U^0$ be the disk total field at radius $c$ and write
$g=\partial_r U^0(c,\cdot)$. An elementary fact we need is

$$
       f\ne 0,\quad f\text{ a trigonometric polynomial}
        \quad\Longrightarrow\quad
        \overline f g-f\overline g\text{ has infinite Fourier support}.
        \tag{6}
$$

Indeed for incidence at angle $\alpha$, expansion of the plane
wave and the Bessel Wronskian give, with $H_m=H_m^{(1)}$,

$$
          g_m=-\frac{2i}{\pi c}\,
                  \frac{i^{|m|}e^{-im\alpha}}{H_{|m|}(c)}
$$

for the coefficient of $e^{im\theta}$. For $m\to+\infty$,
$H_m(c)\sim-i(m-1)!(2/c)^m/\pi$ by the
[fixed argument large order formulas](https://dlmf.nist.gov/10.19).
Thus $|g_{m+1}/g_m|\to0$ and
$\overline{g_{-m}}/g_m=(-1)^m(1+o(1))$.
Let $s$ be the largest exponent occurring in either $f$ or
$\overline f$. In coefficient $m+s$ of the left side of (6),
division by $g_m$ gives
$(\overline f)_s-(-1)^m f_s+o(1)$. Vanishing for both parities
would give two zero leading coefficients, proving (6).

## 2. The unscaled fields

On compact subsets of $r>c$ the $U_n$ are uniformly bounded by
the [exterior estimate](unrestricted-planar-enclosure.md) followed
by doubling along paths from outside. We can assume smooth local
convergence there to $U^+$. Its difference from the incident wave
is outgoing. For instance, the Fourier coefficients are outgoing
Hankel multiples on each exterior circle, a property preserved
under local convergence. The outgoing solution with the same trace
on any one such circle has those very coefficients farther out.

Divide $U_n$ by $1+h_n$. These fields are bounded on both circles
$r=c\pm l$ by (4) and the exterior bound. They are uniformly
bounded between the circles by the maximum principle applied to
the modulus, extended by zero in $A_n$. Here and below the
modulus, or the positive part of any real projection, satisfies

$$
                        (\Delta+1)u\ge0                         \tag{7}
$$

in distributions across sound-soft material. This follows by
convex approximation vanishing near zero, or by testing on
positive superlevels and passing to zero. Comparison is valid
on this thin annulus, for example by the strictly positive
supersolution $\cos(2(r-c))$ for small $l$. Testing the field
equation with the conjugate times a squared cutoff gives a
uniform local $H^1$ bound across the layer for the zero extensions.
The obstacle boundary term is zero. Hence the limits on both
sides have the same trace at $r=c$.

If $h_n\to\infty$ the two traces would be $p$ and zero. Thus
$h_n$ is bounded. Pass to $h_n\to h$ and use the same $H^1$
bound for the unscaled fields. The inner limit is $hV$, and
$U^+$ has trace $hp$. It is $U^0$ plus the outgoing solution with
finite Fourier data $hp$, so its radial derivative is $g$ plus
a trigonometric polynomial. In particular both limits are smooth
up to $r=c$.

We cannot prescribe a transmission law for the unknown material.
However the vector field

$$
               \overline{U_n}\nabla U_n-U_n\nabla\overline{U_n}
$$

extended by zero has zero divergence across the whole layer,
by the equation and the Dirichlet data. Its distributional limit
is the same expression evaluated on the two limiting fields
by strong local $L^2$ and weak local $H^1$ convergence. Equality
of the two normal components implies that
$h(\overline p g-p\overline g)$ is a trigonometric polynomial,
since all other terms have finite angular support. By (6), $h=0$.
Thus $U^+=U^0$. The argument applies on every subsequence,
proving both convergence assertions.

## 3. A bound on the field in the layer

Let $M_n$ be the maximum of $|U_n|$ on $|r-c|\le\epsilon_n$,
using the zero extensions. We claim

$$
                 M_n\le C(\epsilon_n+h_n^{1/(P+1)}).              \tag{8}
$$

First $M_n\to0$. Otherwise take maximum points tending to a point
on $r=c$ and use the mean inequality on a fixed disk of radius
$s$ about each. By (7) and the uniform bound, the point value
is at most the disk average of the modulus plus $Cs^2$. Pass
to the limit using strong local $L^2$ convergence. The limiting
field is zero inside and $U^0$ outside, continuous and zero on
the circle. Let $s\downarrow0$.

On either side of the layer, within a fixed small distance $l/2$
of its edge, we have

$$
                 |U_n|\le M_n+C\,\operatorname{dist}
                         (r,[c-\epsilon_n,c+\epsilon_n]).        \tag{9}
$$

Indeed take $t$ to be that distance on each side and $l_0=l/2$.
Use the radial supersolution $M_n+B(2t/l_0-t^2/l_0^2)$ for (7),
with $B$ fixed larger than the uniform bound and $l_0$ small.
The term $-2B/l_0^2$ dominates the first derivative and value
terms for either orientation.

At a maximum point in the layer use the same mean inequality on
a disk of radius $s=\eta M_n$ with $\eta>0$ a small fixed number.
We can assume $\epsilon_n\le s/16$, as otherwise (8) follows.
A subdisk of radius $s/8$ centered $3s/4$ radially inward has
$c-\epsilon_n-r\ge s/2$. There (5) bounds $|U_n|$ by
$C h_n s^{-P}$. Elsewhere in the averaging disk (9) bounds the
modulus by $M_n+Cs$. Hence

$$
       M_n\le(1-1/64)(M_n+Cs)+C h_n s^{-P}+Cs^2 .
$$

Choosing $\eta$ small proves (8).

Set $\delta_n=\epsilon_n+h_n^{1/(P+1)}$. On $r=c+\epsilon_n$
the outgoing difference $U_n-U^0$ now has supremum at most
$C\delta_n$. On a fixed slightly larger circle the same bound
follows by the outgoing expansion, since for radii $r_1>r_0$
the sum of $|H_{|m|}(r_1)/H_{|m|}(r_0)|$ is uniformly bounded
when both radii range over compact positive intervals separated
by a fixed gap. This follows from the same large order asymptotic
or the three-term recurrence. Comparison across the thin annulus
between these circles then gives

$$
             |U_n-U^0|\le C\delta_n,\qquad
                      c+\epsilon_n\le r\le c+l/2 .               \tag{10}
$$

## 4. A sign comparison when the gap signal is not exponentially small

Suppose along a subsequence that
$\epsilon_n\log(1/h_n)\to0$. Then also
$\delta_n\log(1/h_n)\to0$. Use (4) along a further subsequence.
Fix a phase $\beta$ and an open angular interval on which
$\Re(e^{i\beta}g)$ is bounded below by a positive number.
In a smaller sector around that arc, (10) and Taylor expansion of
$U^0$ show that the nonnegative functions

$$
                     u_n=(-\Re(e^{i\beta} V_n))_+
$$

satisfy, for fixed constants $D,C$,

$$
 \begin{aligned}
 u_n&=0                      &&\text{if }r-c>D\delta_n,\\
 u_n&\le C |r-c|^{-P}        &&\text{if }r-c<-D\delta_n,\\
 u_n&\le C/h_n               &&\text{everywhere in the sector}.
 \end{aligned}                                                    \tag{11}
$$

Here the second estimate is (5) with $D\ge2$. The sector has
fixed small radial height on each side. We claim $u_n$ is uniformly
bounded on its compact subsets, including across the circle.

To verify this, suppose $u_n(z)=m$ is large at a point in a smaller
sector. By (11) it must lie within $C_1(\delta_n+m^{-1/P})$ of
the circle. Average on a disk about $z$ of radius

$$
                      s=B(\delta_n+m^{-1/P})
$$

with $B$ a sufficiently large fixed constant. The disk must be in
the sector and $s$ small, as ensured below. The part within
$C_2(\delta_n+m^{-1/P})$ of the circle has area at most one eighth
of the disk for large $B$ and fixed $C_2$. Indeed a circle near
a point is a graph with bounded slope in tangent coordinates, so
the area of this part is at most a constant times the disk radius
times the indicated thickness. Choose $C_2$ first, large enough
that (11) gives $u_n\le m/4$ off that part. If the disk supremum
were at most $2m$, (7) and the mean inequality would give

$$
                      m\le m/4+2m/8+2ms^2/8<m .
$$

There is therefore a point within $s$ with value at least $2m$.

Starting at any unbounded sequence of values $m=m_n$ in a compact
subset, iterate this implication. By the last bound in (11) it takes
at most $O(1+\log(1/h_n))$ doublings to exceed the global bound.
The sum of the required radii through that many steps is at most

$$
       C_3\big[\delta_n(1+\log(1/h_n))+m_n^{-1/P}\big]=o(1)
$$

by geometric summation. All disks thus stay in the sector with
small radii, and iteration gives a contradiction. This proves
the claim.

On compact subsets on the inner side of the circle $u_n$ tends to
$(-\Re(e^{i\beta}V))_+$. On the outer side it tends to zero.
The uniform local bound and (7) prevent a positive inner trace.
Indeed use the mean inequality at a fixed point just inside, with
a small fixed averaging radius, and pass to the limit in $n$ by
dominated convergence. Move the center to the circle and then
decrease the radius to zero. A positive inner trace would be at
most half itself, since the outer half has limit zero.

Consequently for every phase, at each angle,

$$
      \Re(e^{i\beta}g)>0\quad\Longrightarrow\quad
                              \Re(e^{i\beta}p)\ge0 .
$$

Whenever $g\ne0$ this forces $p$ to be a nonnegative real multiple
of $g$ by separation in the real plane. Thus $\overline p g-p\overline g$
vanishes everywhere, including zeros of $g$, contradicting (6).
This proves (2).

## 5. The cost of a straight passage

Under (3) reduce $w_n$ to $\min(w_n,\epsilon_n)$ if necessary,
preserving (3). Start in the gap with $V_n$ bounded, or equivalently
$|U_n|\le C h_n$ there on fixed compact subsets. Use the radial
line of the passage. Up to distance $w_n$ from the inner edge
of the layer, disks whose radii are a small fixed fraction of
their distance to that edge give $O(1+|\log w_n|)$ applications
of (1) in [the doubling theorem](planar-doubling-along-fluid-paths.md).
Along the segment and for distance $w_n$ on either side, disks
of radius $w_n/32$ suffice. Indeed at distance $t$ past an endpoint
the clearance is at least $\max(t,w_n-t)\ge w_n/2$. This part costs
$O(1+\epsilon_n/w_n)$ applications. Continue with expanding disks
on the outside to a fixed positive distance. For example, radii
equal to $1/32$ of the distance to the edge and steps of half a
radius ensure each next disk lies in the current double.
Finally a bounded number of fixed disks takes us to one fixed
exterior disk where $U^0$ is nonzero, uniformly in the angle of
the passage. We obtain

$$
            \log(1/h_n)\le C(1+|\log w_n|+\epsilon_n/w_n).
$$

Multiplication by $\epsilon_n$ contradicts (2) under (3).

[Checks](check_thin_layer.py) test the parity obstruction, the
geometric summation and the passage scales. The proof is independent
of numerical tolerances.

**What worked.** Conservation of the imaginary part of the normal
flux forces the unscaled limit to be the disk field. The comparison
of signs then detects even a vanishingly small field on the other
side of the layer.

**Where this stops.** A layer with sufficiently long or narrow
passages may allow exponential attenuation. The argument also
uses $Z_1(c)Z_{20}(c)\ne0$ to keep the normalized inner trace
nonzero. Each order separately has further zeros.
