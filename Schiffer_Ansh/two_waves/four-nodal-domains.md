# Four nodal domains forced by two prescribed waves

Let $D_1,D_2$ be distinct bounded planar sound-soft obstacles with
$C^2$ boundaries and connected exteriors $E_1,E_2$. Fix $k>0$ and
any two different incident directions, including opposite directions.
Suppose that the two complex far-field patterns agree for each wave
at every observation direction. Let $G$ be the unbounded component
of $E_1\cap E_2$. One may also include in $G$ all bounded components
on which both total fields agree.

**Theorem.** For each nonempty connected component $C$ of either
$E_i\setminus\overline G$, there is a real linear combination of the
real and imaginary parts of the two total fields of $D_i$ with at
least **four nodal domains in $C$**. These are the connected regions
where the combination is nonzero. In particular

$$
             k^2|C|>(4+10^{-17})\,\pi j_{0,1}^2 ,
 \tag{1}
$$

where $j_{0,1}$ is the first positive zero of $J_0$. No assumption
on the number of holes, diameter or boundary regularity of $C$ is
needed. The small explicit surplus in (1) is secondary to replacing
the previous factor of [just over three](two-prescribed-eigenspaces.md)
by four.

For nested obstacles this applies to each connected part of the gap,
including when both obstacles have additional common components.
If the common exterior is connected it applies to each open component
of either material difference. For example in that case

$$
 k^2\max\big\{|D_1\setminus D_2|,|D_2\setminus D_1|\big\}
       \le 4\pi j_{0,1}^2
$$

is sufficient for any two distinct plane waves to distinguish them.
In general one must count the regions cut off from the unbounded
common exterior as specified above.

## 1. Finding a combination with four nodal domains

We prove a more general assertion. In any bounded connected plane
domain $C$ having just one regular real analytic boundary arc with
$C$ locally on one side, **every real $2r$-dimensional subspace of a
single Dirichlet eigenspace, $r\ge2$, contains a function with at least
$r+2$ nodal domains**. All Dirichlet spaces use $H^1_0(C)$.

For the application, the four real fields are independent Dirichlet
eigenfunctions on $C$ by the
[boundary and independence argument](two-prescribed-eigenspaces.md).
In particular zero extension and truncation handle rough parts of
the boundary. To see why the required analytic arc exists, join a
point of $C$ to infinity inside $E_i$. The first exit from $C$ lies
in $E_i\cap\partial G$ on the other obstacle's wall. In a sufficiently
small disk the fluid side of that $C^2$ wall is connected, lies in
$E_i$ and meets $G$, so it is in $G$. The opposite side is locally
in $C$. The native fields of $D_i$ are real analytic across this arc
and vanish on it. A nonzero real component has nonzero gradient
somewhere on the arc, since otherwise continuation by zero from one
side would give a weak Helmholtz solution with an open zero set.
The analytic implicit function theorem gives the asserted subarc.
Some $C$ exists since there is an open material difference.

We use the rotation argument for a sphere from
[Bérard and Helffer, Section 3.1](https://arxiv.org/html/2202.06587v5#S3.SS1),
and the approximation of a planar operator by a sphere operator in
[Chen, Long and Zhang, Proposition 2.2](https://arxiv.org/pdf/2611.39408).
For restoring the eigenvalue we use the project's
[one-arc argument](../../scratchpad/planar-multiplicity-from-one-dirichlet-arc.md).
We give the details needed here because an eigenvalue multiplicity
bound alone does not guarantee the claimed number of nodal domains
in the prescribed subspace.

**The sphere argument.** Let $L=-\Delta_g+V$ on a smooth Riemannian
two-sphere, with smooth real $V$, and fix a real $2r$-dimensional
subspace of one eigenspace. Suppose each nonzero member has at most
$r+1$ nodal domains. At any point $x$, vanishing to order at least
$r$ costs at most $1+2(r-1)$ real linear conditions. Indeed after
the constant term each next leading homogeneous term is harmonic in
orthonormal coordinates. Nonzero solutions have finite order and at
order $b\ge1$ have $2b$ alternating sign sectors by the local nodal
expansion for smooth Schrödinger equations
([Bérard and Helffer, Chapter 2](https://arxiv.org/html/2202.06587v5#S2)).

The $2b$ sectors meet at least $b+1$ distinct domains. For a direct
count join marks in each one of the represented domains by an embedded
tree in that domain. Draw spokes from $x$ to the marks, stopping at
the first contact with the corresponding tree, and contract the trees.
The resulting connected bipartite graph on the sphere has $2b$ edges
and one more vertex than the number of domains represented. No face
has length two, since consecutive spokes have opposite signs and a
single doubled bridge cannot be a face of length two in this connected
graph with at least two edges. Euler's formula gives the count.
Also two different domains cannot have interlacing pairs of spokes
in the cyclic order. A path joining one pair away from $x$, closed
by its two spokes, separates the other pair.

Consequently every nonzero member vanishing to order at least $r$
at $x$ has order exactly $r$ and all its $r+1$ domains are represented
there. The space of those members is a line. Otherwise their leading
terms span the harmonic polynomials of degree $r$. Choose two with
leading terms $\rho^r\cos(r\theta)$ and $\rho^r\sin(r\theta)$.
Combine them with coefficients $\cos t,\sin t$, $0\le t\le\pi$.
Label the sectors continuously. Their partition by membership in
a common nodal domain is locally constant. A connection persists by
keeping a compact path of strict sign and nearby sector marks. No
merger is possible since the number of classes is constant.
At $t=\pi$ the function is the negative of the starting one and the
sector labels have shifted by one. A class contains two labels since
$2r>r+1$. Take such labels $i,j$ in cyclic order. They are nonadjacent
since signs alternate. Then $i+1,j+1$ would also be together in a
different class, of opposite sign. The pairs interlace, a contradiction.

The one-dimensional kernel of the jets of orders below $r$ now
varies continuously with $x$ by constant rank. The $2r$ unit tangent
directions where its leading harmonic vanishes form a covering of the
sphere since the roots are simple and independent of the generator's
scale. Simple connectivity gives a continuous choice of one direction
on the entire sphere. This contradicts the hairy ball theorem.
Thus some combination has at least $r+2$ nodal domains on the sphere.

**Preserving the chosen subspace.** Write $\lambda$ for the eigenvalue
on $C$, $h$ for its full multiplicity and $u_1,\ldots,u_h$ for a real
orthonormal basis starting with a basis of the selected subspace.
The $h(h+1)/2$ products $u_i u_j$ for $i\le j$ are independent.
Indeed at the analytic arc the eigenfunctions are analytic up to
the arc by Dirichlet boundary regularity. In coordinates tangent to
it, the leading terms are multiples of $\rho^s\sin(s\theta)$.
Elimination gives a basis with distinct orders. In a product relation,
take the smallest sum of two orders present. At that sum the cosine
frequencies given by the absolute differences are distinct and below
the sum frequency. The sine product formula forces all corresponding
coefficients to vanish. Independence is unchanged by a basis change.
Thus we can choose real $W_j\in C_c^\infty(C)$ for which

$$
   v\longmapsto \left[\int_C W(v)u_i u_l\right]_{i,l=1}^h,\qquad
                  W(v)=\sum_j v_j W_j
 \tag{2}
$$

is an isomorphism onto the symmetric $h$ by $h$ matrices. Otherwise
some nonzero linear combination of the products would annihilate
every test function.

Give the sphere a smooth metric Euclidean on a coordinate disk
containing $\overline C$ in its interior. We construct nonnegative
smooth potentials $B_n$ on it, zero eventually on every compact
subset of $C$ and at least $n$ on the complement of $C$, such that

$$
 R_n=(-\Delta_g+B_n+1)^{-1}\longrightarrow
 R=(-\Delta_C^D+1)^{-1}
 \tag{3}
$$

in operator norm on $L^2$ of the sphere, using restriction and zero
extension on the right. Exhaust $C$ from within by increasing smooth
relatively compact domains $C_n$. The restricted Dirichlet resolvents
converge strongly by projection in the shifted energy inner product
and density of compactly supported tests. For each fixed $C_n$ take a
smooth nonnegative function vanishing precisely on $\overline C_n$
and multiply by a constant tending to infinity. Bounded right sides
give a uniform $H^1$ bound and a uniform bound on the integral of
the potential times the squared modulus. Weak limits vanish outside
$\overline C_n$, hence restrict to $H^1_0(C_n)$ by smoothness.
Testing inside identifies the strong $L^2$ limit. In both steps
compactness of bounded sets of $H^1$ in $L^2$ and self-adjointness
yield norm convergence. Indeed for unit inputs converging weakly
along a subsequence, all subsequential strong output limits agree
with the limiting operator applied to the weak limit, by testing
against fixed inputs. Choose the multiplier to give error below
$1/n$ in this second step and the required bound outside $C$.

Add $W(v)$ to each operator. The new resolvents
$R_n(I+W(v)R_n)^{-1}$ and their first derivatives converge uniformly
on a small parameter ball by (3). Isolate $\tau=(1+\lambda)^{-1}$
with a small spectral contour. Project the basis $u_i$ to the
corresponding cluster and orthonormalize by the inverse square root
of the Gram matrix. In these bases the resolvent matrices $M_n(v)$
converge in $C^1$ to $M(v)$, with $M(0)=\tau I_h$ and $M'(0)$ equal
to $-\tau^2$ times (2). Terms from differentiating the frames cancel
by orthonormality at a scalar matrix. The maps

$$
       v\longmapsto v-M'(0)^{-1}\big(M_n(v)-\tau I_h\big)
$$

are contractions of a fixed small closed ball into itself for large
$n$, since their derivatives have norm at most $1/2$ there and their
values at zero tend to zero. Thus some $v_n\to0$ restores the exact
eigenvalue with its full multiplicity. The first $2r$ vectors in
the resulting frames converge to the original chosen basis in $L^2$
and locally uniformly inside $C$ by interior elliptic estimates.

**Returning the nodal domains to $C$.** Choose a unit real combination
$f_n$ of those first $2r$ vectors with at least $r+2$ domains on the
sphere. Pass to convergent coefficients. Then $f_n$ tends in $L^2$
and locally uniformly in $C$ to a unit member $f$ of the chosen
space. Pick $r+2$ distinct nodal domains of $f_n$ and restrict $f_n$
to each, extending by zero and normalizing separately to norm one.
Write $g_{n,i}$ for these normalized pieces. Each belongs to $H^1$
by truncation, and testing on that nodal piece gives

$$
 \int\big(|\nabla g_{n,i}|^2+B_n g_{n,i}^2\big)
                    \le \lambda+\|W(v_n)\|_\infty .
$$

For all the pieces at once, pass to strong $L^2$ and almost everywhere
limits $g_i$. Each has norm one and vanishes almost everywhere outside
$C$ since $B_n\ge n$ there. In each set where $g_i\ne0$ choose a point
$x_i$ of convergence inside $C$ with $f(x_i)\ne0$. This is possible
since $f$ is nontrivial and analytic on the connected domain $C$.
Use the representatives equal to zero off the respective open domains.
Then $x_i$ lies in the $i$-th chosen domain for all large $n$.
If two such points were joined inside a nodal domain of $f$, the
compact joining path would have $|f|$ bounded below and would join
them in one domain of $f_n$ by local uniform convergence. This is
impossible. This proves the assertion on $C$.

Applying it with $r=2$ gives four nodal domains of an actual real
combination of the measured fields. Each has area at least
$\pi j_{0,1}^2/k^2$ by the Faber–Krahn inequality, since the
restriction extended by zero has Rayleigh quotient $k^2$. This
already gives the factor four. The following estimate makes the
strict surplus uniform.

## 2. Why the four regions cannot all be nearly disks

Scale lengths by $k/j_{0,1}$, keeping the letter $C$ for the scaled
domain, so $\lambda=j_{0,1}^2<6$. Suppose

$$
          |C|\le(4+\epsilon)\pi,\qquad
          \epsilon=10^{-17},\qquad t=10^{-8}.
$$

There are exactly four nodal domains of the combination above, each
of area between $\pi$ and $(1+\epsilon)\pi$. For each, the level set
argument in [Experiment 2](two-prescribed-eigenspaces.md) gives a
connected open subset $H_i$ of area at least $(1-4t)\pi$ whose outer
Jordan curve encloses a region $J_i$ satisfying

$$
 B_r(z_i)\subset J_i\subset B_s(z_i),\qquad
 r=0.9996,\qquad s=1.0004 .
 \tag{4}
$$

Here and below these decimals are exact. For clarity, use the positive
normalized restriction on a nodal domain. It is continuous and vanishes
on its boundary for the physical fields. The coarea and rearrangement
step in that experiment applies with $t$ in place of its $\tau$ and
$\epsilon$ in place of its $\delta$, since

$$
 \frac{(2t+t^2-\epsilon)t^2}{(1+\epsilon)(t+\epsilon)}
                    > 6\epsilon .
$$

It supplies a regular superlevel of area at least $(1-t)\pi$ and
perimeter at most $2\pi(1+t)$. The largest component gives $H_i$
by isoperimetry. The constant-speed Fourier estimate there gives
an error at most $\sqrt{2h_0}$ from a circle of radius between
$\sqrt{1-4t-h_0}$ and $1+t$, with $h_0=6t+t^2$. This proves (4).
The four outer curves lie in different nodal domains and cannot be
nested, since even two of the disjoint $H_i$ exceed the area
$\pi(1+t)^2$ allowed inside one curve. Thus the inner disks in (4)
are pairwise disjoint. Importantly, they may contain holes of $C$.
We only use

$$
 |z_i-z_j|\ge2r\quad(i\ne j),\qquad
 \left|C\setminus\bigcup_i B_s(z_i)\right|\le17\pi t .
 \tag{5}
$$

**Seven low eigenfunctions.** The four restrictions to the nodal
domains extended by zero span a space of Rayleigh quotient $\lambda$.
Its intersection with the full eigenspace has dimension one, since
any eigenfunction equal to a multiple of the original combination
on one open nodal domain is that same multiple throughout $C$.
Adding the four original real fields therefore yields at least seven
dimensions, still of quotient $\lambda$ by the weak eigenfunction
equation. This count agrees with the
[seven-mode argument for two prescribed waves](../../scratchpad/two-wave-disk-bound-by-native-eigenfunction-products.md).
By min-max there are at least seven Dirichlet eigenfunctions through
$\lambda$, counting multiplicities.

In their low spectral space impose the four linear conditions of
zero integral on $B_r(z_i)$, using zero extension to the plane.
Take three real orthonormal solutions $v_1,v_2,v_3$ of the conditions.
Put $Q=\sum_{l=1}^3 v_l^2$. Then

$$
          \sum_l\int|\nabla v_l|^2\le3\lambda<18,\qquad
          Q\le e\lambda/(4\pi)<1.3\quad\text{a.e.}
 \tag{6}
$$

For the latter bound any unit vector in the low space is the
Dirichlet heat flow at time $u>0$ of an input of norm at most
$e^{u\lambda}$, by multiplying its coefficients by $e^{u\lambda_j}$.
The absolute value of this flow is bounded by the free heat flow of
the absolute input, by the maximum principle on smooth interior
exhaustions and passage to the limit. To justify the passage, the
resolvent convergence in (3) for the exhaustion implies heat operator
convergence by continuous functional calculus applied to
$x\mapsto\exp(-u(x^{-1}-1))$, extended by zero at zero.
The free Gaussian has $L^2$ norm $(8\pi u)^{-1/2}$. Take
$u=1/(2\lambda)$ and maximize over unit combinations of the three
vectors, using a countable dense set of coefficients. This proves (6).
Thus the mass of $Q$ outside the four inner disks is at most

$$
             1.3\pi\big(4(s^2-r^2)+17t\big)<0.027 .
 \tag{7}
$$

**Traces on the inner disks.** At each center consider the rays from
radius $r$ to $r+\eta$ where $\eta=0.0016$. If such a ray meets
another disk of radius $s$, its angle $\theta$ from the corresponding
line of centers satisfies

$$
 1-\cos\theta\le \frac{s^2-(r-\eta)^2}{4r^2}
                  <1-\cos(0.05)
$$

by (5) and the cosine rule. Over all twelve ordered pairs this costs
angular measure at most $1.2$ in total. For rays avoiding all the
other enlarged disks, those lying almost everywhere in $C$ from
radius $s$ to $r+\eta$ cost at most $4\cdot17\pi t/(r+\eta-s)$
in total by (5) and polar integration, since $s>1$. Thus the
sum of the exceptional angular measures is below $1.203$.

On almost every remaining ray the three zero-extended functions
vanish together somewhere on the segment by absolute continuity
on radial lines. Their squared trace at radius $r$ is bounded by
$\eta/r$ times the integral of their summed squared radial
derivatives with weight $\rho\,d\rho$. On the exceptional angles
use $Q\le1.3$, which holds also on the traces by that same radial
continuity. Counting any point in the four annuli at most four
times gives, with $e_\theta=(\cos\theta,\sin\theta)$,

$$
 \sum_i\int_0^{2\pi} Q(z_i+r e_\theta)\,d\theta
          \le 1.3\cdot1.203+4(\eta/r)\,18<1.68 .
 \tag{8}
$$

**Disk inequality.** For a real $H^1$ function $v$ of mean zero on
$B_r$,

$$
 \int_{B_r}|\nabla v|^2
      \ge \frac{8}{r^2}\int_{B_r}v^2
                     -3\int_0^{2\pi}v(r e_\theta)^2\,d\theta .
 \tag{9}
$$

It suffices to prove it for smooth functions by density and for
$r=1$ by scaling. For any nonconstant angular mode the radial
energy is at least that of angular order one. Use
$h(\rho)=\rho(1-\rho^2/2)^2$ for which

$$
   -h''-h'/\rho+h/\rho^2-8h=2\rho^3(1-\rho^2)\ge0,\qquad
                         h'(1)/h(1)=-3.
$$

Writing a mode coefficient as $h$ times its quotient by $h$ and
integrating the cross term gives (9) for that mode. The remaining
square is nonnegative and the endpoint at zero gives no term.
For the radial mean write it as $f(\rho^2)$, with $\int_0^1 f=0$.
The squared differences formula for variance and Cauchy–Schwarz give

$$
 \int_0^1 f^2
  =\int_{0<x<y<1}|f(y)-f(x)|^2\,dx\,dy
  \le\int_0^1 u|f'(u)|^2(-u\log u)\,du
  \le e^{-1}\int_0^1 u|f'(u)|^2\,du .
$$

Indeed $\int_{0<x<u<y<1}\log(y/x)\,dx\,dy=-u\log u$.
The radial energy quotient is at least $4e>8$ after substituting
$u=\rho^2$. This proves (9).

Sum (9) over the three functions and the four disjoint disks.
Equations (7)–(8) force total energy at least

$$
               \frac{8}{r^2}(3-0.027)-3\cdot1.68>18.7 .
$$

This contradicts (6), proving (1).
[Exact arithmetic for the constants](check_four_nodal_domains.py)

**Outcome.** The four-domain conclusion refers to a real combination
of the actual measured solutions on each region. No choice of the
second wave after the first measurement is involved. The sphere
argument by itself only gives domains on approximating surfaces.
Normalizing each piece before taking limits is what prevents loss
of a domain with small amplitude. The area restriction does not rule
out larger regions, and by itself does not bound the area of a
competitor in terms of the true obstacle.
