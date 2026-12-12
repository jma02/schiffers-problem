# How many planar obstacles can match two prescribed waves?

Let $D\subset B_R(o)$ be a bounded planar sound-soft obstacle with
$C^2$ boundary and connected exterior. Allow disconnected material.
Let $d_1,d_2$ be distinct prescribed unit directions at wavenumber
$k>0$. Count **all** admissible obstacles giving both full complex
patterns of $D$, including $D$ itself. Let $L$ be this count and set

$$
       S=\max(1,kR),\qquad
       Q=\begin{cases}
           S&\text{if }D\text{ is star-shaped about }o\in D,\\
           S^2&\text{in general}.
          \end{cases}
$$

**Theorem.** There is an absolute constant $C$ such that for
nonparallel directions

$$
              \log_2 L\ \le\ \frac{C Q^2}{1-|d_1\cdot d_2|}.
 \tag{1}
$$

For every distinct pair, **including opposite directions**, and
every $\epsilon>0$ we have also

$$
              \log_2 L\ \le\
                     C_\epsilon Q^{2+\epsilon}/|d_1-d_2| .
 \tag{2}
$$

These are one-sided bounds. No size or component-count bound is
imposed on the competitors. For example, at right angles the
exponent in the list bound is $O(S^4)$ in general and $O(S^2)$
in the star-shaped case.

We will obtain (1) from a bound on the area hidden by any finite
subfamily. For one direction this bound weights the area by the
squared sine of the angle to the incident axis. It follows by
testing the acoustic current with the sum of the radial distance
and the incident phase. Two nonparallel waves remove the weight.

This proof uses Jonathan Ma's
[uniform angular cutoff](../../finite-list/one_wave_native.tex#L895)
and the project's [finite-list comparison tree](../../finite_list_short.tex#L384).
The angular cutoff also strengthens the earlier enclosure results,
as explained in Section 1.

## 1. The scale in the enclosure bounds

Translate and rescale to $o=0$, $k=1$, adjusting incident phases.
For a real direction $d$ write $U=e^{id\cdot x}+w$ for the true
total field, and set $r=|x|$, $\theta=x/r$, $B=e^{-ir}w$.
For a sufficiently large absolute $a_0$ put $a=a_0 Q$. We use

$$
 \begin{aligned}
    |w|&\le C Q/\sqrt r &&(r\ge a),\\
    \int_{a<r<2a}(|U|^2+|\nabla U|^2)\,dx &\le C Q^2,\qquad
    \int_{r>a}|\nabla B|^2\,dx \le C Q^2 .
 \end{aligned}
 \tag{3}
$$

Here is a verification. By (4) of
[the incidence count](counting-directions-at-one-point.md)
the outgoing Hankel coefficients $b_m$ in $w$ satisfy
$|b_m|\le e^{C H}(C S)^{|m|}/|m|!$, where
$H=S^2\log(2S)$ in general and $H=S$ in the star-shaped case.
Their absolute sum beyond order $C_1 Q$ is bounded by one
for $C_1$ large, by the factorial. The flux bound
$\sum |b_m|^2\le\sum |b_m|$ then gives
$$
       \sum |b_m|^2\le C Q,\qquad
       \sum |b_m|\le C Q,\qquad
       \sum (1+m^2)|b_m|^2\le C Q^3.
 \tag{4}
$$
For the last estimate the same tail is exponentially small
in $|m|$ after increasing $C_1$.

For $l=|m|\le r/4$ let $v(r)=\sqrt r\,H_l^{(1)}(r)$,
$\lambda=l^2-1/4$. We have $|v|\le C$ by
[the Nicholson estimate (8)](unrestricted-planar-enclosure.md) and
$v''+(1-\lambda/r^2)v=0$. Therefore
$$
   \left(|v'|^2+(1-\lambda/r^2)|v|^2\right)'
          = 2\lambda |v|^2/r^3,\qquad
               \Im(\bar v v')=2/\pi.
$$
The second equality is the Wronskian. At infinity for each fixed
order the energy in parentheses tends to $4/\pi$ by the
[Hankel asymptotics](https://dlmf.nist.gov/10.17).
Integration back to $r\ge4l$ gives
$|v'-iv|^2\le C(1+l^2)/r^2$. Hence each such radial factor after
removing $e^{ir}$, including its angular exponential, has gradient
of size at most $C(1+l)r^{-3/2}$.

For $l>r/4$ with $r\ge a$, the contributions including $b_m$
to $w$ and $\nabla B$ are bounded by $C e^{-l}$.
Indeed the preceding factorial bound times
$C r^{-1/2}(1+2l/r)^l$ from the order recurrence gives at most
$C e^{C H}[C'(S/l+S/r)]^l$.
An extra $C(1+l/r)$ suffices for the gradient by the derivative
recurrence and monotonicity in the order. Taking $a_0$ sufficiently
large absorbs the exponential prefactor and the derivative cost
in both choices of $Q$.

The absolute sum in (4) proves the first line of (3). Parseval
and (4) give the angular integrals of $|w|^2$ and $|\nabla B|^2$
bounded by $C Q/r$ and $C Q^3/r^3$, respectively. Integrating
proves the second line of (3).

**Improved enclosure.** In particular the two conclusions of the
[forward-ray theorem](forward-ray-enclosure.md) hold with the present
$Q=S^2$ in place of $S^4$ in the unrestricted case. Indeed (3)
bounds every matching radius by $C Q^2$ using a farthest point.
The same estimates on any fixed multiple of the annulus in (3)
give an exterior cutoff source supported in $B_{C Q}$ of $L^1$
norm at most $C Q^{3/2}$. These are exactly the hypotheses used
in Section 1 of the forward-ray proof, including the earlier
supporting-point argument at that enlarged scale. Thus for every
$\gamma>0$ all matching obstacles lie within
$C_\gamma Q^{1+\gamma}$ of the forward ray of each measured direction,
and within $C_\gamma Q^{1+\gamma}/|d_1-d_2|$ of the origin.

The [one-wave little-oh improvement](below-the-forward-length-scale.md)
also holds at this $Q$. In its complex series estimate (5) multiply
by the coefficient bound above. The high-order bracket there is
now $C(S/l+S/Q^2)\le C'/S$ for $l>C_1 Q$. This is at most
$S^{-1/2}$ for large $S$, sufficient to absorb $e^{C H}$ by
choosing $C_1$ large. The low orders use the absolute sum in
(4). The rest of that proof is unchanged.

## 2. A weighted area inequality from one wave

Take any finite family of matches containing $D$. Write $O$
for the unbounded component of their common exterior and set
$K=\mathbb R^2\setminus O$. This fills all bounded gaps in the
union of the closed solids. In particular $K\subset B_{C Q^2}$
after enlarging $C$, since the outer region of that disk is
connected and free. For each measured wave,

$$
       \int_K (1-(d\cdot\theta)^2)\,dx\le C Q^2 .
 \tag{5}
$$

Indeed put $\Omega=(\mathbb R^2\setminus\overline D)\setminus\overline O$.
In its fluid part the frontier of $O$ is covered
by candidate boundaries, and $U$ vanishes there by Rellich's
lemma on $O$ and continuity. It also vanishes on the native wall.
Thus $U|_\Omega$ belongs to $H^1_0(\Omega)$ by truncating positive
and negative parts of its real and imaginary components away from
zero. No smoothness of the intersections is needed. The frontier
is contained in a finite union of walls of area zero. Beyond
$r=a$, integration over $K$ or $\Omega$ therefore gives the same
result. All integrals in the following computation are over
$\Omega$ unless indicated otherwise.

Let $J=\Im(\bar U\nabla U)$. Testing the equation against a real
weight times $\bar U$ and taking imaginary parts gives
$\int J\cdot\nabla f=0$ for every smooth real weight $f$ on a
neighborhood of the closure. Put $\Phi=r+d\cdot x$ and
$h=1+d\cdot\theta$, so that $\nabla\Phi=d+\theta$ and
$|\nabla\Phi|^2=2h$. For $r>a$ direct expansion gives

$$
       J\cdot\nabla\Phi
       =h|U|^2+\Im\left(\bar U e^{ir}\nabla B\cdot\nabla\Phi\right).
 \tag{6}
$$

In fact the two leading gradients $i d e^{id\cdot x}$ and
$i\theta w$ give the same factor $i h$ on projection onto
$\nabla\Phi$.

Choose a smooth radial cutoff $\chi$ between zero and one, zero
up to $a$, one beyond $2a$, with first two derivatives bounded by
$C/a,C/a^2$. Test with $\chi\Phi$. The term
$\int\Phi J\cdot\nabla\chi$ is $O(Q^2)$ by the annular bound
in (3). In the error in (6) use
$\sqrt{2h}|U||\nabla B|\le h|U|^2/2+|\nabla B|^2$.
We conclude
$$
                   \int\chi h|U|^2\le C Q^2 .
 \tag{7}
$$

The real part of the equation tested with $\chi h\bar U$ gives

$$
    \int\chi h|\nabla U|^2
      =\int\chi h|U|^2+\tfrac12\int \Delta(\chi h)|U|^2
      \le C Q^2.
 \tag{8}
$$

Here $|\Delta(\chi h)|\le C/r^2$ on its support. Its integral
against $|U|^2$ costs at most
$C\int_a^{C Q^2}(1+Q^2/r)\,dr/r\le C' Q^2$ by (3),
with zero cost if the support is empty. The integration by parts
uses the zero trace, or approximation by compactly supported
functions in $H^1_0(\Omega)$.

Finally,
$$
       i(d-\theta)e^{id\cdot x}
           =\nabla U-i\theta U-e^{ir}\nabla B,\qquad
       h|d-\theta|^2=2(1-(d\cdot\theta)^2).
$$
Square the first identity, bound by three times the sum of the
squared moduli on the right, multiply by $\chi h$, and integrate.
Equations (3), (7) and (8) control the result. Adding the disk of
radius $2a$ proves (5).

For two directions the sum of the weights in (5) is bounded below
by $1-|d_1\cdot d_2|$, since the largest eigenvalue of
$d_1d_1^T+d_2d_2^T$ is $1+|d_1\cdot d_2|$. Thus for nonparallel
waves
$$
                   |K|\le C Q^2/(1-|d_1\cdot d_2|).
 \tag{9}
$$

For any distinct pair the improved enclosure in Section 1 with
$\gamma=\epsilon/2$ places every candidate in a common rectangle
of width $C_\epsilon Q^{1+\epsilon/2}$ and length
$C_\epsilon Q^{1+\epsilon/2}/|d_1-d_2|$. It also contains $K$
by connectedness of the exterior of the rectangle. This gives
$$
                  |K|\le C_\epsilon Q^{2+\epsilon}/|d_1-d_2| .
 \tag{10}
$$

## 3. From the common area to a list bound

For clarity there is a useful version with any number $p$ of
distinct matching incident directions. If a finite family as in
Section 2 has $l$ members, then
$$
                     p\log_2 l\le C |K|.
 \tag{11}
$$
Here $K$ is the filled union of the family itself. In particular
the family may be only part of the list for the first direction.
We explain the localization and the factor $p$ so that bounded
chambers far outside this union are never charged to its area.

Use the [wall split in the finite-list proof](../../finite_list_short.tex#L384)
with the first direction. At each split the family is divided
into those having a particular open patch on the frontier of the
common exterior as wall, and those with fluid at the selected
point of that patch. Both classes are nonempty. By continuation
of shared patches the wall class has an entire material component
in common. This gives a binary tree with $l$ leaves. Follow a path
of length at least $\log_2 l$ to a leaf $D_*$.

Each step gives a disjoint nonempty open region inside $K$ with
zero traces for all $p$ waves of one of the candidates. The
candidate can vary between steps. Here are the two cases from
[the comparison tree](../../finite_list_short.tex#L467).

* If the common exterior grows from $O_0$ to $O_1$, take a
  component of $O_1\setminus\overline{O_0}$. This is nonempty by
  regular openness of the exteriors. Use the fields of $D_*$,
  since it survives the step. Both frontiers have zero trace in
  its fluid by equality with the members of the corresponding
  family. These regions for different steps are disjoint by
  nesting and belong to the fluid of $D_*$.

* If it stays fixed, the retained branch has a shared whole
  material component $\overline A$. Its full outside collar
  belongs to the unchanged exterior since the collar is free for
  the retained finite family, is connected and meets the exposed
  patch. Choose a discarded candidate with fluid at that patch.
  Use any component of its fluid inside $A$ meeting the patch
  neighborhood. All its fields vanish on the fluid part of
  $\partial A$ by agreement in the outside collar. The other
  boundary points are on its native wall. These regions lie
  inside distinct material components of $D_*$ since the same
  shared component cannot be selected at a later split.

In each region the $p$ complex total fields of the chosen candidate
are Dirichlet eigenfunctions at one by the same truncation argument.
They are independent by continuation to infinity in that candidate's
exterior and averaging distinct exponentials on a generic ray.
Their zero extensions over all steps give orthogonal subspaces
with disjoint supports, all of Rayleigh quotient one. For an
orthonormal basis $u_1,\ldots,u_N$ of the resulting space,
$N\ge p\log_2 l$. With the unitary planar Fourier convention,
Bessel's inequality applied to the exponential on $K$ gives
$$
            \sum_{j=1}^N |\widehat u_j(\xi)|^2
                         \le |K|/(2\pi)^2 .
$$
By Plancherel the integral of the sum is $N$, and its integral
against $|\xi|^2$ is also $N$. Thus at most $N/2$ of the first
integral lies outside $|\xi|\le\sqrt2$. Integrating the pointwise
bound inside gives $N\le |K|/\pi$. This proves (11).

Take $p=2$ and combine (9) or (10) with (11). These bounds apply
to every finite subfamily containing the true obstacle, so they
give (1) and (2) for the entire list. $\square$

**Consequence for tightly clustered directions.** Every point of
the unbounded nonzero chamber of the first true field belongs to
$O$. Indeed follow a path of nonzero values from infinity. Its
first meeting with a candidate boundary would give a zero value
by continuation on the preceding portion, a contradiction.
Consequently $K$ is contained in the hidden set of the first
pattern. By [the one-wave hidden area theorem](../../finite-list/one_wave_native.tex#L89),
(11) also gives $p\log_2 L_p\le C S^{14/3}$ for the full list
$L_p$ at any $p$ distinct directions. One can take the best of
this estimate and those from any pair using (9)–(11).

**What worked and what remains.** The radial term in $\Phi$ makes
the projection of the two leading gradients identical. Testing
the energy with the same weight then controls area rather than
just field strength. The weight vanishes on the whole incidence
axis, so opposite waves do not remove that degeneracy. The
rectangle estimate remains available there. None of these bounds
forces the two-wave list to contain only the true obstacle.
