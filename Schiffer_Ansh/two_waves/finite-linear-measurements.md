# One complete pattern and arbitrary finite linear measurements of other patterns

Fix $k>0$ in the plane and distinct incident directions
$d_1,\ldots,d_J$ with $J\ge2$. Antipodes are allowed. For each $j\ge2$
prescribe any finite list of bounded complex linear functionals on
$C(S^1;\mathbb C)$ with the uniform norm. The lists and the directions
are chosen before any observation.

**Theorem.** For every $\epsilon>0$ there are two different sound-soft
obstacles with connected exteriors such that, writing

$$
 F(\hat x,d)=u^\infty_{D_K}(\hat x,d)-u^\infty_{D_W}(\hat x,d),
$$

we have

$$
 \begin{aligned}
 F(\cdot,d_1)&=0,\\
 \Lambda(F(\cdot,d_j))&=0
       &&\text{for every prescribed functional at }j\ge2,\\
 0<\|F(\cdot,d_j)\|_\infty&<\epsilon &&(2\le j\le J).
 \end{aligned}
 \tag{1}
$$

The same holds for real linear measurements, by taking the complex
linear extension $\Lambda(f)=L(f)-iL(if)$ of the real part condition.
Arbitrary linear combinations across the finite list of patterns can
also be imposed by treating their summands separately.

Examples include Fourier coefficients, integrals over arcs, integration
against singular finite measures, and point evaluations in any
combination. Thus even a receiver using the whole circle to produce
each of finitely many linear readings can miss the difference exactly.
The full second pattern still distinguishes this particular pair.

As in the [finite point-sample construction](two-prescribed-finite-receivers.md),
the obstacles consist of a common finite collection of small disks
and one of two strictly nested, strictly convex analytic central
components. The area of their difference stays bounded below as
$\epsilon$ decreases. The common disks may be required to lie beyond
any specified distance with total perimeter arbitrarily small.

## 1. A small translation removes a possible degeneracy

Use the normalized coordinates $y=kx-t(1,0)$, $t$ real. A pattern
difference $\widetilde F$ at frequency one in these coordinates gives

$$
 F(-e,d)=k^{-1/2}e^{it(d+e)\cdot(1,0)}\widetilde F(-e,d).
 \tag{2}
$$

By the representation of bounded linear functionals on continuous
functions by finite complex measures, write every prescribed functional
as an integral in the variable $e=-\hat x$. Enlarge the direction list
to the distinct members $d_1,\ldots,d_s$ of $\{\pm d_j:1\le j\le J\}$.
We will make $\widetilde F(-d_i,d_j)=0$ for all $i,j\le s$. Thus
remove the atoms at these finitely many points from all the measures.
Let $\mu_1,\ldots,\mu_r$ be a basis of the span of what remains,
allowing $r=0$. Write

$$
 B_\ell(y)=\int_{S^1} e^{it e\cdot(1,0)} e^{ie\cdot y}\,d\mu_\ell(e).
 \tag{3}
$$

On the circular pair $a<b$ in the [annulus construction](two-prescribed-annulus.md)
use

$$
 \phi_m=J_{|m|}(\rho)e^{im\theta},\qquad
 \psi_m=H^{(1)}_{|m|}(\rho)e^{im\theta},\qquad
 \Delta=S_{B_a}-S_{B_b},
$$

where $(\rho,\theta)$ are polar coordinates of $y$ and $S_D$ is the
outgoing correction for the central obstacle $D$. Then

$$
 \Delta\phi_m=\delta_{|m|}\psi_m,\qquad
 \delta_l=-J_l(a)/H_l^{(1)}(a)+J_l(b)/H_l^{(1)}(b).
$$

The coefficients vanish at $l=1,20$ and are nonzero for $l>b$ by
the radial energy inequality. Let $N$ be the span of the $\phi_m$
with $\delta_{|m|}=0$. This is a finite-dimensional space.

We may choose $t$ arbitrarily small so the $B_\ell$ are linearly
independent modulo $N$. Indeed the plane wave expansion identifies
the Fourier coefficients of a measure, up to nonzero factors, with
the regular circular coefficients of its integral (3). A field with
only finitely many orders therefore comes from a trigonometric
polynomial density, by uniqueness of Fourier coefficients of finite
measures. Every bad $t$ supplies a nonzero measure in the original
$r$-dimensional span with density

$$
                   e^{-it\cos\alpha}p_t(e^{i\alpha}),
$$

where $p_t$ is a nonzero Laurent polynomial. Such densities for
distinct real $t$ are linearly independent. Continue a putative finite
relation to $z\ne0$ using $\cos\alpha=(z+z^{-1})/2$ and put $z=iR$.
As $R\to\infty$ the largest $t$ with nonzero coefficient dominates
exponentially, since a nonzero Laurent polynomial has a leading power
there. Hence at most $r$ translations are bad. Fix a good one.

**What worked.** A test such as integration against a resonant circular
harmonic could otherwise vanish on the entire range of the reference
difference operator. Translation restores independent linear controls
without imposing regularity on the measures.

## 2. Prescribing a few illuminations while controlling the others

Use the [two-ring disk construction](two-prescribed-array.md) on a
fixed sufficiently large closed ball $\overline B_L$. Write $X$ for
the regular Helmholtz fields there with the uniform norm. For a common
array $A$ put

$$
 V_e=P_e+S_A P_e,\qquad P_e(y)=e^{ie\cdot y},\qquad
 T v=(S_A v)|_{\overline B_L}
$$

for central outgoing fields $v$, with their Cauchy norm on a fixed
circle $b<r_0<L$. For continuous affine targets $f_i(z)$ given by
finite sums of circular harmonics on a compact parameter ball, we can
arrange, uniformly in $z$,

$$
 \begin{aligned}
 V_{d_i}&\longrightarrow f_i(z)\quad\text{in }X,\qquad \|T\|\to0,\\
 \sup_{e,z}\|V_e\|_X&\le C,\\
 B_{\ell,A}:=\int e^{it e\cdot(1,0)}V_e\,d\mu_\ell(e)
      &\longrightarrow B_\ell\quad\text{in }X .
 \end{aligned}
 \tag{4}
$$

The first two lines are the disk lemma. The last line needs some care
since the number of disks grows, and the measures need not have
densities. Here is a verification with the same construction.

Fix a compact set $E\subset S^1$ separated from the finite enlarged
direction list. For $e\in E$ the angular phase vectors in the isolated
sum of a group of two rings are $e,e-d_i,e+d_i$. They lie in a compact
set excluding zero. In the normalized sums of the disk lemma the
oscillatory factor is $\exp(in\varphi(2\pi l/n))$, where
$\varphi(\theta)=v\cdot(\cos\theta,\sin\theta)$ for one of these vectors
$v$. The cancellation there is uniform for this compact set. For
each $v$ delete arcs of arbitrarily small total length around the
finitely many points with $\varphi'(\theta)\in\mathbb Z$. Off those
arcs the separation persists on a neighborhood of $v$. A finite
subcover and the summation by parts in the disk lemma give the uniform
claim. The amplitude bounds are uniform for each fixed choice of
the target densities, smoothing tolerance and compact observation set.

In the construction with $m$ groups, enlarge each successive ring
resolution so the isolated sum for every $e\in E$ has norm at most
$1/m^2$ on the central ball and all earlier unit disks. This adds a
condition compatible with arbitrarily large resolutions at each step.
In the notation of the disk lemma $M$ is the interaction between disks
and $Q$ sums their isolated responses at the center. The same-group
bound $D/m$, earlier-to-later bound $1/(4m)$ and the new condition
give $\|MP_e\|\le(D+2)/m$ and $\|QP_e\|_X\le1/m$. Thus

$$
 \sup_{e\in E,z}\|V_e-P_e\|_X
 \le \frac{1+4Be^\lambda(D+2)}m
$$

by the inverse and summation bounds of that lemma. Choose $m$ after
the smoothing and majorant are fixed. Take $E$ to be the complement
of small open neighborhoods of the list. Their total variation for
each $\mu_\ell$ can be made arbitrarily small because we removed its
atoms there. The second line of (4), independent of smoothing and
resolution, controls their contribution. This proves (4) with
continuous dependence on $z$. The bound $C$ can be kept uniform
over families of targets with bounded integrals of the majorants of
their densities as in the disk lemma.

## 3. Satisfying all the limiting equations at a regular point

Use the symmetric complex bilinear form

$$
 \mathcal B(f,g)=\frac{1}{4i}[f,\Delta g],\qquad
 [f,v]=\int_{\partial B_{r_0}}(f\partial_\rho v-v\partial_\rho f)\,ds .
$$

The Wronskian gives
$\mathcal B(\phi_m,\phi_l)=\delta_{|l|}\mathbf1_{m+l=0}$.
For general regular $f$, pairing with all $\phi_l$ therefore detects
every coefficient outside $N$. In particular the space spanned by
the positive orders above $b$ is infinite dimensional and
$\mathcal B$ vanishes identically on pairs in that space.

Choose finite sums $u_2,\ldots,u_s$ of these positive orders with

$$
 \mathcal B(B_\ell,u_j)=0,\qquad
 B_1,\ldots,B_r,u_2,\ldots,u_s
                  \text{ linearly independent modulo }N .
 \tag{5}
$$

This requires only a finite number of linear constraints on an
infinite-dimensional space. First intersect the kernels of the $r$
functionals, then choose each $u_j$ outside the span of the previous
choices, the $B_\ell$ and $N$.

Let $z$ consist of complex entries $x_{\ell j}$ for $1\le\ell\le r$,
$2\le j\le s$ and a symmetric complex matrix $(y_{ij})_{2\le i,j\le s}$
with independent upper triangle. There are finite circular sums
$h_j(z)$, complex linear in $z$, with

$$
 \mathcal B(B_\ell,h_j)=x_{\ell j},\qquad
 \mathcal B(u_i,h_j)=y_{ij}/2 .
 \tag{6}
$$

Indeed (5) and the coefficient test give independent rows on the
space of all finite circular sums, hence a finite set of columns of
full row rank. Fix a linear right inverse on those columns.

Take the two reference inputs $p^{(1)},p^{(20)}\in N$ of the
[finite receiver proof, Section 1](two-prescribed-finite-receivers.md).
For $0<\tau\le1$ use the targets

$$
 f_1=p^{(1)},\qquad
 f_j=\mathbf1_{j=2}p^{(20)}+\tau (u_j+h_j(z)),\qquad 2\le j\le s .
 \tag{7}
$$

The limiting test equations are

$$
 \begin{aligned}
 \tau^{-1}\mathcal B(B_\ell,f_j)&=x_{\ell j},\\
 \tau^{-2}\mathcal B(f_i,f_j)&=y_{ij}+\mathcal B(h_i(z),h_j(z)),
                         \qquad 2\le i\le j\le s.
 \end{aligned}
 \tag{8}
$$

Here $\mathcal B(u_i,u_j)=0$ because only positive orders occur.
Thus the map is the identity plus a fixed quadratic remainder. Choose
a parameter ball of radius $\rho>0$ so small that this remainder has
norm at most $\rho/4$ throughout. Also require
$\|\Delta(u_j+h_j(z))\|$ in outgoing Cauchy norm to be bounded below
by some $c>0$ there for every $j\ge2$. This is possible by (5).

## 4. Passing to one physical pair

Apply (4) to (7) with $\tau$ fixed. For completeness, the
[first-column construction and observation formula](two-prescribed-finite-receivers.md)
give the following equations. The two analytic central walls $K,W$
are chosen as functions of the first local input $p$, solving
$p=V_{d_1}+T w(p)$ by contraction, where $w(p)$ is their common
outgoing correction. Then the first patterns agree exactly. The
walls converge to the circles uniformly in $z$. Put

$$
 Q_A=(I-S_K T)^{-1}S_K-(I-S_W T)^{-1}S_W .
$$

We have $Q_A\to\Delta$ in operator norm, and Green's identity gives

$$
 \widetilde F(-e,d)=\frac{\kappa}{4i}[V_e,Q_A V_d],
             \qquad \kappa=\sqrt{2/\pi}\,e^{-i\pi/4}.
 \tag{9}
$$

Insert $B_{\ell,A}$ or $V_{d_i}$ into the first slot and $V_{d_j}$
into the second input of (9). After division by $\kappa\tau$ or
$\kappa\tau^2$, respectively, the results converge uniformly on the
parameter ball to (8), by (4). Take the approximation error below
$\rho/4$. The actual map is continuous and differs from the identity
by at most $\rho/2$. Subtract it from the identity and apply Brouwer's
fixed point theorem on the underlying real ball. At the fixed point
the actual map is zero. Reciprocity and equality of the first pattern
give the missing row and column indexed by $1$. Replacing the removed
atoms therefore preserves all the zeros. Equation (2) proves the
claimed physical measurement equalities.

Finally $\|Q_A V_{d_j}\|$ lies between $c\tau/2$ and $C'\tau$ for
all $j\ge2$ if the approximation is sufficiently accurate at fixed
$\tau$. The constant in the second line of (4) is uniform for (7)
as $\tau$ varies. Thus (9) gives the required upper bound by first
choosing $\tau$ small, then the approximation sufficiently accurate.
If a complete additional pattern vanished, Rellich's lemma would
give $v+Tv=0$ on a collar of the reference circle, with
$v=Q_A V_{d_j}$. Gluing the outgoing wave to $-Tv$ inside produces
an entire outgoing wave and hence $v=0$, a contradiction.
The geometric claims follow from convergence to the two distinct
circles and the perimeter and distance choices in the disk lemma.

**What worked and what remains.** The translation handles functionals
that annihilate all of the original circular differences. The added
uniform estimate away from the prescribed directions permits arbitrary
finite measures, including measures with infinitely many atoms. The
number of linear conditions must be finite. Their choice can affect the
translation, the orders, the array and the walls. The construction
gives no single pair matching a complete second pattern and makes no
claim about measurements chosen after the first pattern is seen.
