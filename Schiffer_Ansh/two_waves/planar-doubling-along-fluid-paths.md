# A uniform doubling estimate in every fluid disk

Fix $k>0$, $R,L<\infty$ and finitely many distinct unit directions
$d_1,\ldots,d_N$ in the plane. Let $D\subset B_R$ range over all
bounded sound-soft obstacles with $C^2$ boundary and connected
exterior. There is no uniform bound on the number of components,
their curvature or their separation. Write $U_j$ for the total
field of $\exp(ikd_j\cdot x)$.

**Theorem 1.** There is a constant $C$ depending only on these
fixed data such that for every disk $B(p,4t)\subset B_L\setminus \overline D$,

$$
             \sup_{B(p,2t)} |u|\le C\sup_{B(p,t)} |u| .          \tag{1}
$$

This holds for every complex linear combination $u=\sum c_j U_j$,
including opposite incidences. It also holds for every real
combination $u=\Re\sum c_j U_j$ if the list contains no opposite
pair. More generally for the real version it suffices to restrict
the coefficient vectors to a fixed real subspace on which
$c\mapsto\Re\sum c_j\exp(ikd_j\cdot x)$ is injective.

Here the factor 4 in the empty disk hypothesis leaves room outside
the disk of radius $2t$ on the left of (1). The estimate applies even to
disks in nearly closed chambers,
regardless of how small the field is there. We first prove a
sequential statement which also permits some real combinations
with zero real incident part.

## 1. Counting large values

Let $u_n$ be real Helmholtz solutions in the connected exteriors
of $D_n\subset B_R$, continuous up to and zero on their boundaries.
Suppose that after multiplying by nonzero real numbers they converge
smoothly on compact subsets of $|x|>R_0$, $R_0>R$, to a nonzero
Helmholtz solution. We claim (1) with one constant for this sequence.
Discard identically zero terms. Finite initial terms can equally be
treated by the argument below for a constant sequence.

Take a circle enclosing $B_R$ and $B_L$, contained in $|x|>R_0$,
on which the limiting solution is nonconstant. Such a circle exists.
At a sufficiently distant point with nonzero gradient one can vary
the center in a small disk about the origin to avoid a normal
parallel to that gradient. The gradient cannot vanish everywhere
far away, by the equation and analytic continuation. On this circle
the angular derivative of the limit is analytic and has finitely
many zeros, each of finite order. Near a zero of order $l$ its
$l$-th derivative stays nonzero also for sufficiently late terms.
Rolle's theorem thus gives a uniform bound on the number of critical
points of the traces. Real rescaling does not affect that count.

Consequently, for every $a>0$ there are at most a fixed number
of components of $\{|u_n|>2a\}$ containing a point of $B_L$ with
$|u_n|>10a$. Those meeting the circle use distinct open arcs of the
superlevel set on it, in the sense that each connected component of
the trace set belongs to only one planar component. Their number
is bounded by the critical point count plus two. All others are
confined inside the circle, and each costs area at least
$3\pi/(8k^2)$. Indeed, on such a component $A$ take the sign making
$w=\pm u_n/a$ positive and let $M=\max_A w>10$. Extend $w-2$
on $A$ by zero elsewhere to obtain $h$. Then $\Delta h\ge-k^2M$,
by smooth convex approximations to the positive part vanishing in
a neighborhood of zero, applied only on $A$. The mean inequality
for $h+k^2M|x-x_0|^2/4$ on the disk of radius $1/k$ centered at
a maximum point gives

$$
              M-2\le M k^2 |A|/\pi+M/8 .
$$

This proves the count. It is uniform over all thresholds.

## 2. Growth toward the edge of an empty disk

We prove the stronger weighted estimate, for some fixed positive
integer $P$ and all disks $B(p,s)\subset B_L\setminus\overline D_n$,

$$
 \sup_{|x-p|<s} (1-|x-p|/s)^P |u_n(x)|
                        \le \sup_{B(p,s/4)}|u_n| .                \tag{2}
$$

It implies (1) with $C=2^P$. If it fails for arbitrarily large $P$,
select such a sequence. The count above also applies to repetitions
of any one term, using a suitable circle for that term, so we may
take indices tending to infinity or a constant term. Use coordinates
centered at each disk center. Choose $x_*$ maximizing
$(s-|x|)^P |u_n(x)|$ in the closed disk. By failure of (2),
$s/4<r_*=|x_*|<s$. Let $\delta=s-r_*$, $\mu=P/\delta$, and $e$
be the unit radius pointing **inward** at $x_*$. Define

$$
          v(X,Y)=u_n(x_*+(X e+Y e^\perp)/\mu)/u_n(x_*).
$$

Every fixed compact set eventually lies inside the rescaled disk.
There, uniformly on that compact set,

$$
 \frac{s-|x_*+(X e+Y e^\perp)/\mu|}{\delta}
              =1+\frac X P+O(P^{-2}),
$$

because $\delta/r_*\le3$. Maximality gives
$|v|\le(1+X/P+O(P^{-2}))^{-P}$. Also $\Delta v=-(k/\mu)^2 v$
and $\mu\to\infty$. By interior estimates and diagonal extraction
a subsequence tends in local $C^1$ to an entire harmonic function
$V$ with $|V|\le e^{-X}$ and $V(0,0)=1$. These conditions determine it.
Indeed $V_X-iV_Y$ is holomorphic in $Z=X+iY$ and has magnitude at
most a constant times $e^{-X}$ by the gradient estimate on unit
disks. Thus $e^Z(V_X-iV_Y)$ is constant by Liouville's theorem.
Contact at zero makes the constant $-1$, giving

$$
                         V=e^{-X}\cos Y .
$$

Fix an arbitrarily large integer $m$. On the $2m$ parallel
segments $Y=j\pi$, $1\le j\le 2m$, $-3\le X\le1$, the signed
solutions $(-1)^j v$ are eventually positive, strictly decreasing,
and above 10 at the starting points. The segments start **outside**
the circle $r=r_*$ and cross it once in cyclic order, by the radius
expansion and the direction of the segments. On that whole circle
$|u_n|\le |u_n(x_*)|=a$. Thus the components counted from these
starts at threshold $2a$ are outside the circle, and up to the
crossing each segment meets only its own component and the low
set $|u_n|\le2a$.

Their partition of the $2m$ marked points by component is
noncrossing. Indeed inversion maps the exterior of the circle
to a punctured disk. Interlaced distinct classes would give disjoint
paths joining alternating boundary points by using the segments
and paths in their components. This contradicts planar separation.
Each class has a single parity. Join consecutive members in the
linear order of each class by straight chords in the disk. These
chords form a forest with $2m$ minus the number of classes as its
edge count. Each face has at least one circle edge by acyclicity,
and an even number since only circle edges change parity. There
are at most $m$ faces, hence at least $m+1$ classes. This contradicts
the uniform count and proves (2).

This reverses the direction of the
[enclosure argument](unrestricted-planar-enclosure.md).
The fixed exterior circle is essential to this proof because
components can now run out to infinity.

## 3. Plane waves

To disprove a uniform estimate one could take a sequence of
examples with unit coefficient vectors. Pass to convergent
coefficient vectors. By [Theorem 2 of the enclosure estimate](unrestricted-planar-enclosure.md)
after scaling, the outgoing corrections are uniformly
$O(|x|^{-1/2})$ outside a fixed large disk. Interior estimates
give smooth subsequential convergence there on compact sets.
The limiting incident sum is nonzero since the directions are
distinct. A nonzero exponential sum cannot decay uniformly at
infinity, by averaging its squared modulus on a ray separating
its frequencies. This applies to the real incident part as well
under the injectivity hypothesis, after collecting equal frequencies.
In the real case Section 1 therefore applies directly.

In the complex case the full limit is nonzero. Choose two fixed
phases, independent modulo $\pi$, for which the real parts after
rotation of the limit are both nonzero as functions. At most one
phase modulo $\pi$ is forbidden. Apply the sequential estimate
to each rotated real part and invert the fixed real two-by-two
matrix. This proves (1) uniformly by contradiction. The same
argument gives (2) with a fixed multiplier on the right for
complex solutions, if desired.

**Corollary.** The vanishing order of any nonzero solution in
Theorem 1 at any fluid point of $B_L$ is at most $\log_2 C$.
Indeed for the first nonzero homogeneous Taylor term of degree
$l$ the ratio in (1) tends to $2^l$ as $t\downarrow0$.

## 4. Passing to an accessible moving wall

Here is a useful consequence for either version of (1), including
the sequential one. Normalize solutions by any nonzero scalar
allowed in that version. Suppose they are bounded on a fixed open
disk in a connected open set $G\subset B_L$ whose compact subsets
eventually lie in the fluid. Then they are locally uniformly bounded
in $G$. Indeed along a compact path in $G$ a finite chain of disks
with fourfold enlargements still in $G$ propagates a bound by (1).
Interior estimates now give subsequential smooth convergence on
compact sets. If the starting fields have already been shown to
converge in a smaller open set, continuation uniquely determines
the limit throughout $G$.

Assume additionally that in a fixed rectangle in orthonormal
coordinates $(x,y)$ the graphs $y=g_n(x)$ are boundary arcs
with a common Lipschitz bound $M$, and converge uniformly to $g$.
There is a fixed height $h>0$ such that the strips
$0<y-g_n(x)<h$ are fluid throughout the horizontal interval,
and the limiting strip lies in $G$. Shrink the interval about
any interior point as needed. Then the limiting solution on the
strip extends continuously by zero to the graph.

We include the details because bounds on interior compact sets
alone do not pass a boundary condition to the limit. First there
are fixed $A,P>0$ such that on a smaller strip, with
$\rho=y-g_n(x)$,

$$
                         |u_n(x,y)|\le A\rho^{-P}.              \tag{3}
$$

At a fixed small height this follows from compactness. Descend
vertically from that height in steps of length at most
$\rho/[16(1+M)]$ at current height $\rho$, using that full
step except possibly the last. A disk of that small radius
has fourfold enlargement in the strip, and its double contains
the next disk. The number of steps is $O(1+|\log\rho|)$.
This gives (3) by (1).

In a small fixed disk $B$ centered on the limiting graph use
only the upper side, extending by zero below the moving graph
inside $B$. Let $d(z)$ be distance to $\partial B$ and maximize
$d^P |u_n|$ there. We may assume a positive maximum, at $z$.
Write $d=d(z)$. Choose a small constant $\eta>0$. On $B(z,\eta d)$,

$$
                        |u_n|\le H=(1-\eta)^{-P}|u_n(z)|.
$$

There is a fixed $\alpha>0$ depending only on $M$ such that if
$\rho(z)\le\eta d/4$, at least fraction $\alpha$ of this disk lies
below the graph. For instance use the rectangle of horizontal
half-width $\eta d/[8(1+M)]$ and downward displacements between
$\eta d/2$ and $3\eta d/4$. The zero extension satisfies
$\Delta |u_n|\ge-k^2 H$ on this disk, by convex approximation
of the modulus with a cutoff near zero. The mean inequality gives

$$
              |u_n(z)|\le H(1-\alpha+k^2\eta^2 d^2/8).
$$

Choosing $\eta$ sufficiently small makes this impossible.
Thus $\rho(z)>\eta d/4$ and (3) bounds the weighted maximum.
This gives a uniform bound on the half disk.

Finally for a point $q_n$ of the moving graph in a still smaller
disk let $M_n(r)$ denote the supremum of the zero extension in
$B(q_n,r)$. At every point of $B(q_n,r/8)$ the mean inequality
on a disk of radius $r/2$ there gives, for all sufficiently small
$r$,

$$
                         M_n(r/8)\le (1-\beta) M_n(r)
$$

with fixed $\beta>0$. Indeed the averaging disk contains
$B(q_n,r/4)$ with a fixed fraction below the graph, and the
$O(k^2r^2)$ term is absorbed. Iteration proves uniform continuity
to zero at those graph points. This proves the asserted trace
on passing to the limit.

[The checks](check_fluid_paths.py) test the moving graph estimates
and the need for uniform control at the exterior circle.

**What worked.** The large-value count gives a scale-independent
bound in fluid disks. The zero data then turn the power loss in
(3) into a uniform local bound at a moving graph.

**Where this stops.** The constant can depend on the enclosing
radius and the directions. Paths in the limiting fluid are needed
for propagation. The real estimate for combinations of opposite
incidences needs separate attention when the entire exterior real
limit vanishes.
