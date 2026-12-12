# Two zero traces when the negative Laurent series is infinite

Use the planar hypotheses of the
[one-component theorem](one-component-of-a-continued-annulus.md).
In particular $K,W$ are bounded Jordan domains with $\overline K\subset W$.
The same admissible separated obstacles $A$ may be present outside
$\overline W$ on both sides, or $A$ may be empty.

**Theorem.** Suppose that a conformal map $F$ of the annulus
$a<|t|<b$ onto $W\setminus\overline K$ maps the inner circle to
$\partial K$, is injective and regular on a neighborhood of the closed
annulus, and is holomorphic on $\mathbb C^*$. If **either** zero or
infinity is a removable singularity or a pole of $F$, then

$$
 u^\infty_{K\cup A}(\,\cdot\,,d)\ne u^\infty_{W\cup A}(\,\cdot\,,d)
 \qquad(k>0,\ d\in S^1).
$$

The new case is a pole at infinity with an essential singularity at
zero. In particular, $F(t)=t+h(1/t)$ is allowed for **every** entire
$h$ for which the geometric assumptions hold. For example take
$h(z)=\epsilon\exp(\exp z)$ on any fixed closed annulus, with nonzero
$\epsilon$ sufficiently small. There is no bound on the order of growth.
The result excludes matching for either member of a prescribed pair.

The idea is to hold one complex coordinate fixed at a physical exterior
value. The derivative of the field in the other coordinate changes by
a nonzero entire function after a turn around the obstacle. The two
zero traces give estimates at two distinct points. A finite Laplace
integral between them then approximates that derivative exponentially
well by a single-valued function. Continuing the approximation around
a circle contradicts the change after one turn.

## 1. Physical coordinates and the change after one turn

The case of a pole or removable singularity at zero was proved
[here](annulus-with-an-entire-positive-part.md). Suppose henceforth that
the singularity at zero is essential and $F$ is meromorphic at infinity.
Normalize $b=1$ and put $c=a^2\in(0,1)$. Suppose equality holds.
We use the maps $G,H$ and the continued field from Sections 1–2 of the
[one-component proof](one-component-of-a-continued-annulus.md).
There $F=H\circ G$, with $G$ holomorphic and nonvanishing on
$\mathbb C^*$, of winding zero or one, and $H$ has a simple pole at
infinity. The winding of a parameter circle under $F$ about any point
of $K$ is one. In particular $F$ cannot be regular at infinity.
Indeed, if $F=\sum f_n t^n$, the signed area inside the outer curve is
$\pi\sum n |f_n|^2>0$ by integration around that circle.

An essential singularity of $G$ at infinity would give distinct
finite limits of $H(G(t))$ along sequences there by Casorati-Weierstrass.
Thus $G$ is meromorphic at infinity. Its winding excludes a zero and
$F$ excludes a finite nonzero limit. So $G$ has a simple pole and

$$
 F(t)=\alpha t+h(1/t),\qquad \alpha\ne0,\quad
 h\text{ transcendental entire}.
 \tag{1}
$$

Moreover $G$ is the physical section applied to $F$ for all sufficiently
large $|t|$, because $H$ is invertible near infinity and the physical
section is this inverse. This is why the branch at infinity below is
the one determined by the data, even in the presence of $A$.

Write $F^\#(v)=\overline{F(\bar v)}$. Use independent complex coordinates
$X=x_1+i x_2$ and $Y=x_1-i x_2$, and let $p=k^2/4$.
By the entire continuation in logarithms in
[Section 1 of the preceding proof](annulus-with-an-entire-positive-part.md),
the field pulled back by $X=F(s),\ Y=F^\#(v)$ is entire in
$\log s,\log v$. That proof of continuation needs only holomorphy on
$\mathbb C^*$ and the representation through $H,T$. For this use one
takes any entire lift of $G(e^u)$ to its logarithm.

Take $s$ on the inverse near infinity, and $v=1/t$. We denote the
result by $U(X,t)$, on the logarithmic covers of $|X|>R_0$ and
$t\ne0$. Put $Y(t)=F^\#(1/t)$. The equation and the zero identities
on the two circles give

$$
 U_{Xt}=-pY'(t)U,\qquad
 U(F(ct),t)=U(F(t),t)=0
 \quad (|t|\text{ sufficiently large}).
 \tag{2}
$$

In the first zero identity the lifts are $\log c+\log t,-\log t$,
and in the second $\log t,-\log t$. This follows by the identity
theorem from the original real circles. We always follow these lifts.

For $|X|$ large and $|t|$ small the physical Green representation
applies in both independent coordinates, by continuation from
$Y=\bar X$. On increasing $\log X$ by $2\pi i$ it adds an entire
function $P(X,Y)$, with $P\not\equiv0$. Here are the details. On a
large enclosing circle represent the scattered field by its exterior
Green formula. At a source point $z$ on that circle the squared
distance is $Q=(X-z)(Y-\bar z)$. The outgoing kernel
$(i/4)H_0^{(1)}(k\sqrt Q)$ has logarithmic term
$-(4\pi)^{-1}J_0(k\sqrt Q)\log Q$, with entire remainder in $Q$.
Thus $P$ is the same boundary integral with kernel
$-(i/2)J_0(k\sqrt Q)$. The incident plane has no change. On the real
plane the circular average formula for $J_0$ writes $P$ as a nonzero
constant times the superposition of plane waves with density the
scattered far field. That density cannot be zero by Rellich's lemma
and the nonvanishing incident trace. Injectivity of the Fourier
transform of finite measures proves the assertion. Also
$P_{XY}=-pP$, so $P_X$ cannot vanish identically.

Fix a small nonzero $t_0$ with $P_X(\cdot,Y(t_0))\not\equiv0$.
Such values exist by holomorphy. We will use the initial function
$U_X(X,t_0)$ up to large $|X|$ on bounded ranges of lifted arguments.
Both $U$ and $U_X$ there are bounded by $C\exp(C|X|)$, directly
from the plane wave and the Green formula (the Bessel series costs
at most a polynomial times $\exp(C\sqrt{|X|})$ for fixed $Y$).
Increase $R_0$ to ensure these estimates on the closed exterior
used below.

## 2. Approaching the essential singularity

We describe explicitly the scales and paths used in (2). Write
$Y(t)=g(t)+\bar\alpha/t$ with $g=h^\#$, and
$M(l)=\max_{|t|=e^l}|g(t)|$. There are $l_j\to\infty$,
$R_j=e^{l_j}$, points $T_j=R_j e^{i\theta_j}$ of maximum modulus,
$|\theta_j|\le\pi$, and $m_j\to\infty$ such that, with $M_j=M(l_j)$,

$$
 \frac{g(T_j e^{w/m_j})}{g(T_j)}\longrightarrow e^w
 \quad\text{locally uniformly in } w.
 \tag{3}
$$

We need a little more than (3). For some $L_j\to\infty$ arbitrarily
slowly, with $L_j/m_j\to0$, the variation of $Y$ along the radial
path from a fixed large radius to $T_j e^{-L_j/m_j}$ is $o(M_j)$.

Indeed, put $\phi=\log M$. Use the intervals in the
[proof of (9)](annulus-with-an-entire-positive-part.md). For
completeness, $\phi$ is convex by the three-circles theorem and its
right derivative tends to infinity by the coefficient bounds. Let
$b_n$ be the first point where that derivative is at least $2^n$,
for $n$ large. Infinitely often $b_{n+1}-b_n\ge2^{-n/2}$ since
$b_n\to\infty$. Split the middle half of such an interval into
$\lfloor2^{n/4}\rfloor$ equal pieces. Choose a piece where the
derivative varies by at most $2^n/\lfloor2^{n/4}\rfloor$ in the
interior. Take $l_j$ at its midpoint and $m_j=\phi'_+(l_j)$.
On bounded real $u$-intervals,
$\phi(l_j+u/m_j)-\phi(l_j)\to u$ uniformly. The quotients in (3)
are locally bounded and any limit has modulus at most $e^{\Re w}$
and value one at zero. The maximum principle proves (3).

Cauchy's estimate in the logarithm with radius $1/m_j$ bounds the
radial variation for $g$ by

$$
 m_j\int_{l_*}^{l_j-L_j/m_j} M(l+1/m_j)\,dl .
$$

Choose $l_*$ fixed with $\phi'_+\ge1$ beyond it. Where $l+1/m_j$
is at most $b_n$ this integral including the prefactor is at most
$m_j M(b_n)=o(M_j)$ since $\phi(l_j)-\phi(b_n)\ge2^{n/2}/4$.
On the remaining part it is at most
$2M_j\exp(-(L_j-1)/2)$ by the lower slope $2^n\ge m_j/2$.
The inverse power in $Y$ adds bounded variation.

Suppress $j$ in the next steps. Define

$$
 D=\alpha T_j,\quad
 x=X/D,\quad y(t)=\frac{D}{|D|}\frac{Y(t)-Y(t_0)}{M_j},
 \quad N=\sqrt{p|D|M_j},\quad V(x,t)=U(Dx,t).
$$

In particular $R_j=o(N)$ by transcendence. Then

$$
 V_{xt}=-N^2 y'(t)V,\qquad V(q_\sigma(t),t)=0,\qquad
 q_\sigma(t)=F(\sigma t)/D,\quad \sigma\in\{c,1\}.
 \tag{4}
$$

The two points are
$c+o(1),1+o(1)$ when $t/T_j\to1$ on the near lift.

Fix a large positive constant $B$. For the Laplace variable $\zeta$,
take $0<|\zeta|<3$ on a sector of the logarithmic cover
$-\tfrac14<\arg\zeta<2\pi+\tfrac14$. We will integrate from $t_0$
to a holomorphic choice $t_\zeta$ satisfying $y(t_\zeta)=-B\zeta$.
All estimates below are uniform on each compact subregion, including
both lifts of the positive ray. Paths have the following three parts.

1. A bounded path in logarithms from $t_0$ to $e^{l_*+i\theta_j}$.
2. The radial path just estimated. On these two parts the total
   variation of $y$ is $o(1)$.
3. In the coordinate $t=T_j e^{w/m_j}$, go from $w=-L_j$ to the
   point with $y=-B\zeta$, first rotating $y$ at its initial small
   modulus and then following the ray of $-B\zeta$.

To justify the last part, (3) gives
$y(T_j e^{w/m_j})=\eta_j e^w(1+o(1))$, $|\eta_j|=1$,
on compact sets, with the same relative approximation for the
$w$-derivative. By a diagonal choice decrease the rate of $L_j$
so this holds on $|w|\le 3L_j$. The logarithm after division by
$\eta_j$ is $w+o(1)$ with derivative $1+o(1)$ there. It is injective
by integration along segments and its image contains $|w|\le2L_j$
by Rouché's theorem. Use bounded arguments of $\eta_j$ and the
given lifts of $\zeta$ to specify the rotation. The last path has
length $O(L_j+1)$ in $w$, variation at most $3B+o(1)$ in $y$, and
length $o(1)$ for each $q_\sigma$. On all three parts,

$$
                  \Re(y/\zeta)\le o(1).
 \tag{5}
$$

On the last ray this real part is nonpositive.

## 3. Estimates from the separate zeros

We claim along these paths that

$$
 \begin{aligned}
 |V(c,t)|+|V(1,t)| &\le \exp(o(N)),\\
 \sup_{c\le x\le1}|V_x(x,t_\zeta)|
       &\le\exp\big((C\sqrt{1+B}+o(1))N\big),
 \end{aligned}
 \tag{6}
$$

with $C$ independent of $B\ge1$. At $t=t_0$ the physical estimates
in Section 1 give $\exp(o(N))$ for $V,V_x$ on fixed bounded
$x$-sets where $|Dx|\ge R_0$ and the lifted arguments stay bounded.

Here is a useful path estimate. Work on a compact sector of the
$x$-cover, say $R_0/|D|\le |x|\le C_0$ with a fixed sufficiently
large bounded interval of arguments about zero. Its intrinsic path
diameter is bounded uniformly by radial and circular paths. Choose
$l_*$ and $C_0$ large enough that on parts 2 and 3 the sector contains
the $q_\sigma(t)$ with their indicated lifts and the segment $[c,1]$.
This follows from (1), taking $q_\sigma(t)$ close in relative terms to
$\sigma t/T_j$. We have used the same lift of $\arg D$ throughout.

Write $f=V_x$. If $q(t)$ moves in the sector and $V(q(t),t)=0$,
then along the path, parameterized by $\tau$,

$$
 \frac{d}{d\tau} f(x,t(\tau))=
      -N^2\dot y\int_{q(t)}^x f(s,t)\,ds .
$$

For $h_0>0$ give $f$ the supremum norm with weight
$\exp(-h_0\,\operatorname{dist}(x,q(t)))$ in intrinsic distance.
The integral has operator norm at most $1/h_0$, by integration
along shortest paths. Moving $q$ by arclength $l$ changes the norm
by a factor at most $e^{h_0 l}$. Hence the final weighted norm is
at most the initial one times

$$
              \exp\left(h_0\,\mathrm{length}(q)
                        +N^2\,\mathrm{var}(y)/h_0\right).
 \tag{7}
$$

This follows also by taking the upper derivative of the norm and
applying Gronwall's inequality. All field evaluations are in holomorphic
charts on neighborhoods of the sectors.

On part 1 use a fixed base point $x_*=X_*/D$ with $|X_*|>R_0$.
The extra term in the integral is $V(x_*,t)$, uniformly bounded
on these compact lifted paths. The inhomogeneous estimate adds
at most $N^2\mathrm{var}(y)\sup|V(x_*,t)|$ to the initial norm
before multiplication in (7). Taking
$h_0=N\sqrt{\mathrm{var}(y)+1/N}$ gives $\exp(o(N))$ across
the whole sector, including the cost of removing the weight.
Part 2 uses (7) with either zero and the same choice of $h_0$
for that part. The length of $q$ is bounded by (1), and again
the whole sector costs $\exp(o(N))$.

On part 3 use the two zeros **separately**. For $\sigma=c,1$ take
$\delta_j>0$ tending to zero bounding both the length of $q_\sigma$
and its distance to $\sigma$ throughout that part. Use
$h_0=N/\sqrt{\delta_j}$ in (7). The norm, and $f$ on the segment
from $q_\sigma(t)$ to $\sigma$, are bounded by $\exp(o(N))$ for fixed $B$.
Integration from the zero proves the first estimate of (6). For
the second take instead $h_0=N\sqrt{1+B}$ and remove the weight on
the entire sector. This proves (6).

Put $f_j(x)=V_x(x,t_0)$. A direct integration now gives

$$
 I_j(\zeta)=\int_c^1 e^{-N\zeta x} f_j(x)\,dx
 =e^{-Nc\zeta}A_j(\zeta)-e^{-N\zeta}B_j(\zeta)+E_j(\zeta),
 \tag{8}
$$

where $A_j,B_j$ are holomorphic on the lifted regions above with
$|A_j|+|B_j|\le e^{o(N)}$, and $|E_j|\le e^{-10N}$.
Precisely, any fixed compact portion of the indicated sector is
available for all sufficiently large $j$. To see this, differentiate

$$
 \partial_t\left(e^{-N\zeta x+Ny/\zeta} V_x\right)
 =\frac{N y'}{\zeta}
       \partial_x\left(e^{-N\zeta x+Ny/\zeta} V\right).
$$

Integrate on $[c,1]$ and then on the path in $t$. The two coefficients
in (8) are respectively

$$
 \frac{N}{\zeta}\int_{t_0}^{t_\zeta} e^{Ny/\zeta}V(\sigma,t)\,dy,
                       \qquad \sigma=c,1 .
$$

The integrands are holomorphic on the logarithmic cover of $t$,
so these integrals are holomorphic in $\zeta$. Their bounds follow
from (5)–(6). The terminal integral has the factor $e^{-BN}$,
and its remaining factors cost at most
$\exp((3+C\sqrt{1+B}+o(1))N)$. Choose $B$ sufficiently large once.

## 4. Inverting the finite integral

We give the details since a sharp cutoff in a Fourier inversion alone
would leave errors too large for the argument. We know
$|f_j|\le e^{o(N)}$ in a fixed complex neighborhood of $[c,1]$.
Choose $d_0>0$ small enough for the rectangle with real part in
$[c,1]$ and imaginary part in $[-d_0,d_0]$ to lie there.

Near $\zeta=i$ use the two holomorphic functions

$$
 L_s^+(\zeta)=\int_s^{s-i d_0} e^{-N\zeta(v-s)}f_j(v)\,dv,
                      \qquad s=c,1 .
$$

Near $\zeta=-i$ use $L_s^-$ with upper endpoint $s+i d_0$.
On sufficiently small fixed disks around the indicated points the
functions are bounded by $e^{o(N)}$. Moving the segment in (8)
down or up, respectively, gives a second decomposition of $I_j$
with coefficients $L_c^\pm,L_1^\pm$. The error is the displaced
horizontal integral. Its modulus, even after multiplication by
$e^{Nc\zeta}$ or $e^{N\zeta}$, is $\le e^{-\gamma N}$ for some
$\gamma>0$ on these disks, since $|\Re\zeta|$ is small and
$|\Im\zeta|$ close to one.

Compare the decompositions where $\Re\zeta$ is positive and bounded
away from zero in each disk. Multiplying by $e^{Nc\zeta}$ makes the
second coefficient exponentially small, hence $A_j-L_c^\pm$ is
exponentially small there. On a subdisk with strictly negative
real part the same argument gives exponential smallness of
$B_j-L_1^\pm$. Each difference is bounded by $e^{o(N)}$ on the
whole disk. Consequently on smaller disks centered at $\pm i$,

$$
        |A_j-L_c^\pm|+|B_j-L_1^\pm|\le e^{-\gamma_1 N}
 \tag{9}
$$

for some $\gamma_1>0$. Here and below the propagation used is
elementary. Apply the maximum principle to the logarithm of the
modulus on a disk with a closed smaller disk removed. The harmonic
function equal to one on the inner boundary and zero on the outer
one has a positive minimum on compact interior sets. A finite
chain of such disks preserves an exponential estimate, with a
possibly smaller positive exponent.

Choose $0<u<1$ so that the horizontal segments $[-u,u]\pm i$
are in (9). Let $\Gamma$ be the counterclockwise rectangle with
vertices $\pm u\pm i$, beginning at $u$ on the positive axis
and ending on its next lift. Define the **entire** function of $x$

$$
 g_j(x)=\frac{N}{2\pi i}\int_\Gamma
                 e^{N\zeta(x-c)} A_j(\zeta)\,d\zeta.
 \tag{10}
$$

First, $|g_j|\le e^{o(N)}$ on compact subsets of $\Re x<1$.
Indeed, at $\zeta=r>0$ the difference of the two lifts of $A_j$
satisfies, by (8),

$$
 |\Delta A_j(r)|\le
       e^{-Nr(1-c)+o(N)}+2e^{-10N+Nrc}
                \qquad (\epsilon\le r\le u).
$$

Shrink the contour to the circle of fixed radius $\epsilon<u$,
retaining the two banks of the positive slit. On the banks the
difference times $e^{Nr(x-c)}$ is exponentially small on each such
compact set. The circle costs $\exp(N\epsilon|x-c|+o(N))$.
Take the upper limit of the logarithm divided by $N$, then let
$\epsilon\downarrow0$. This establishes the bound without assuming
the coefficients in (8) are single-valued.

Second, for any nondegenerate closed interval $J\subset(c,1)$ we claim

$$
                    \sup_J|g_j-f_j|\le e^{-\gamma_2 N}
 \tag{11}
$$

for some $\gamma_2>0$ and large $j$. In (10) discard the left edge,
which is exponentially small for $x\in J$. On the three portions
in the right half-plane, replace $e^{N\zeta(x-c)}A_j$ by
$e^{N\zeta x} I_j+e^{N\zeta(x-1)}B_j$ using (8). The right vertical
edge of the $B_j$ integral is exponentially small. The $I_j$ part,
being single-valued and entire, integrates from $-i$ to $i$ on
the imaginary axis. After multiplication by $N/(2\pi i)$ it gives

$$
 \frac1{2\pi i}\int_c^1
     \left(e^{iN(x-v)}-e^{-iN(x-v)}\right)
                           \frac{f_j(v)}{x-v}\,dv .
 \tag{12}
$$

On the remaining horizontal pieces of $\Gamma$, (9) replaces $A_j$
on the left and $B_j$ on the right by the vertical integrals at $c$
and $1$. All these replacements have exponentially small error since
the multiplying exponentials have modulus at most one there.
For example on the top the left segment runs from $i$ to $-u+i$,
and the right from $u+i$ to $i$. Integrating in $\zeta$ first gives,
up to an exponentially small error,

$$
 \frac1{2\pi i}
 \left(-\int_c^{c-i d_0}+\int_1^{1-i d_0}\right)
             e^{iN(x-v)}\frac{f_j(v)}{x-v}\,dv .
 \tag{13}
$$

The omitted endpoints at $\Re\zeta=\pm u$ are exponentially small
by the distance of $J$ from $c,1$. The bottom gives the negative of
(13) with $i d_0$ replaced by $-i d_0$ and $iN$ by $-iN$ in the
exponential.

In (12) deform the path by a common small detour above $x$ before
separating the terms. The combined integrand is regular there.
Adding (13) gives for the positive exponential the path
$c-i d_0\to c\to1\to1-i d_0$ with that detour. Close it along the
lower horizontal segment, which costs $O(e^{-N d_0+o(N)})$.
This clockwise contour encloses the pole with residue $-f_j(x)$.
The negative exponential closes in the upper half-plane at the
same cost and encloses no pole. The result is $f_j(x)$ up to an
exponentially small error, proving (11).

## 5. A contradiction on a physical circle

Take $r\in\operatorname{int}J$. On a fixed small lifted annulus
about $|x|=r$, of outer radius less than one, the physical estimate
of Section 1 bounds $f_j$ by $\exp(o(N))$ over slightly more than
two turns, since $|D|=o(N)$. The same bound for $g_j$ follows from
(10) and the slit estimate. Thus (11) propagates over two full turns
on the logarithmic cover, with some exponent $\gamma_3>0$. To
start with an interval instead of a disk, apply the same maximum
principle to a small half-disk with diameter inside $J$. Then use
a finite chain of disks. Since $g_j$ has no change, comparing values
separated by one turn now gives, for every argument,

$$
 \sup_{|X|=r|D|}|D\,P_X(X,Y(t_0))|\le 2e^{-\gamma_3 N}.
$$

The radii tend to infinity, and $P_X(\cdot,Y(t_0))$ is entire.
The maximum principle contradicts its choice in Section 1.
This proves the theorem. $\square$

**What worked and what remains.** A single zero in (4) controls
one endpoint of (8). The second gives a separate estimate at the
other endpoint, needed for (9) and the positive slit in (10).
This bypasses any finite bandwidth hypothesis on the angular
Fourier coefficients. In particular the meromorphic end can be
either one. If both ends are essential, the physical coordinate
near infinity need not be an inverse of $F$ there, and the two
scaled endpoints need not stay a fixed distance apart. Moreover
the conformal map of a general analytic annulus need only extend
to a collar. This argument does not give uniqueness for two
prescribed waves for unrestricted obstacles.

**Independent arithmetic check.** The [quadrature script](check_two_zeros.py)
tests the signs in (8) on an exponential solution with a nonzero
terminal integral, then (12)–(13) and the lower correction on
$f(v)=\log(v)\exp((1.1-0.7i)v)$ in a rectangle to the right of zero.
At $N=80$ the largest error at the three sample points was about
$0.036$ before the corrections and $2.3\cdot10^{-13}$ afterwards.
The test checks the local inversion only. This logarithmic function
does not satisfy the full hypotheses leading to (8) with the stated
bounds. No numerical assumption enters the proof.
