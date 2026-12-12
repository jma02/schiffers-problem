# Two zero walls given by one finite Laurent map

The [four-dimensional examples](two-prescribed-annulus.md) give two
nonsymmetric walls on which four independent real Helmholtz solutions
vanish. Can a common set of obstacles outside the walls produce these
solutions from two plane waves? For every pair of walls constructed
there, even one plane wave is impossible. There is no size, shape or
distance restriction on the extra obstacles beyond separation and
connectedness of the exteriors.

## 1. Statement

Identify the plane with the complex numbers. Let $K,W$ be bounded Jordan
domains with $\overline K\subset W$. Suppose that

$$
 F(t)=\sum_{j=-q}^{p}a_jt^j
 \tag{1}
$$

is one-to-one and has nonzero derivative on a neighborhood of the closed
annulus $a\le |t|\le b$, where $0<a<b$. Its image of the open annulus
is $W\setminus\overline K$. Arrange that $|t|=a$ maps to $\partial K$,
by replacing $t$ with $ab/t$ if necessary. We require no injectivity
away from this annulus. Write $q=0$ in the polynomial case and otherwise
take $a_{-q}\ne0$. The highest exponent $p$ is positive, as proved below.

**Theorem.** Let $A$ be empty or a bounded sound-soft obstacle whose
closure is disjoint from $\overline W$. Assume both $D_1=K\cup A$ and
$D_2=W\cup A$ are admissible with connected exteriors. For every $k>0$
and $d\in S^1$,

$$
 u^\infty_{D_1}(\,\cdot\,,d)\ne u^\infty_{D_2}(\,\cdot\,,d).
 \tag{2}
$$

In particular, neither incident direction of a prescribed pair can
give equality. The theorem concerns the annulus **between** the two
walls. Representing each wall separately by an unrelated Laurent map
does not meet the hypothesis.

**Proof.** Suppose the patterns agree. The total field $U$ for $D_1$
agrees with that for $D_2$ throughout the exterior of $D_2$ by Rellich's
lemma and unique continuation. Hence

$$
 (\Delta+k^2)U=0\quad\text{in } E=\mathbb C\setminus\overline{D_1},
 \qquad U|_{\partial K}=U|_{\partial W}=0,\qquad
 U(x)=e^{ikd\cdot x}+w(x),
 \tag{3}
$$

where $w$ is outgoing. We first use both zero traces to continue the
field in the parameter $t$. We then use the single-valued physical
field in $E$ to compare different inverse branches of $F$.

## 2. Continuation on the punctured parameter plane

Put $t=e^{s+i\theta}$ and $v(s,\theta)=U(F(t))$ in the annulus. Then

$$
 v_{ss}+v_{\theta\theta}+Qv=0,\qquad
 Q=k^2|tF'(t)|^2,\qquad
 v(\log a,\theta)=v(\log b,\theta)=0.
 \tag{4}
$$

We claim that $v$ extends to all real $s$, periodically in $\theta$.
In particular $V(t)=v(\log|t|,\arg t)$ is a single-valued real analytic
function on $\mathbb C\setminus\{0\}$, including every critical point
of $F$ there.

Here are details of the continuation. In fact this step works whenever
$F$ is holomorphic on the punctured plane. Write $v_m,Q_m$ for angular
Fourier coefficients. For every compact $s$-interval $I$ and $B>0$,

$$
 C_{I,B}=\sum_{\ell\in\mathbb Z}e^{B|\ell|}
              \sup_I |Q_\ell|<\infty.
$$

For (1) the sum is finite. In general extend the two factors of $Q$
in the angle using $t=e^{s+i\theta}$ and its reflected expression
$e^{s-i\theta}$ with conjugated coefficients. They are holomorphic and
bounded on each closed angular strip for $s\in I$, so a contour shift
by $B+1$ gives the assertion.

Take $I=[\log a,\log b]$. The Dirichlet inverse of
$-\partial_s^2+m^2$ has supremum norm at most $m^{-2}$ for $m\ne0$,
by its positive Green kernel applied to $1$. For fixed $B$ set

$$
 H_N=\sup_m e^{B\min(|m|,N)}\|v_m\|_{L^\infty(I)} .
$$

This is finite for each $N$. Equation (4) gives

$$
 e^{B\min(|m|,N)}\|v_m\|_\infty\le m^{-2}C_{I,B}H_N\quad(m\ne0),
$$

since the ratio of weights at $m$ and $m-\ell$ is at most
$e^{B|\ell|}$. For $m^2>2C_{I,B}$ the right side is at most $H_N/2$.
The remaining finitely many terms have a common bound independent of
$N$. Letting $N$ increase proves decay faster than every exponential.
The differential equation gives this for $v_m''$ too, and then for
$v_m'$ by a difference quotient with fixed step into the interval.

From a middle slice solve the Fourier equations in either direction
over any finite distance $T$. On the pairs $(v_m,v_m'/(1+|m|))$
the free equation $v_m''=m^2v_m$ has propagator bounded by
$C_T e^{|m|h}$ over distance $h$, including $m=0$. At distance
$\tau$ sum the absolute pair norms with weights
$\exp((T+1-\tau)|m|)$. Free propagation from an earlier slice is
bounded between these norms. The forcing from $Qv$ is bounded at
each slice by $C_{I',T+1}$ times the norm there, where $I'$ covers the
propagation interval. The iterated integral series converges by the
bound $C_T(C_T C_{I',T+1}T)^j/j!$ times the initial norm at step $j$.
The same iteration proves uniqueness in these norms and agreement
on the original interval. The spare exponential weight permits
termwise differentiation in the angle, and the equations give the
second derivatives in $s$. Analytic elliptic regularity in (4) gives
real analyticity. Since $T$ is arbitrary, the claim follows.

## 3. Comparing inverse branches from infinity

The loop $F(ae^{i\theta})$ winds once positively around $K$ because
the annulus lies on its exterior side and $F$ preserves orientation.
For $z\in K$ the argument principle on $a<|t|<R$ therefore gives
the winding on $|t|=R$ minus one as a nonnegative integer. If $F$
had no positive power, this would fail for large $R$ and
$z\in K$ different from $F(\infty)$. Thus $p\ge1$. Taking $R$
large, the number of preimages in $|t|>a$, counted with multiplicity,
is

$$
 \begin{cases}
 p,&z\notin\overline K,\\
 p-1,&z\in K .
 \end{cases}
 \tag{5}
$$

Let $\Sigma$ consist of the finite critical values of the rational
map $F$ and also $F(0)$ if finite. Away from $\Sigma$ the inverse
branches over the finite plane give a covering of degree $p+q$.
Indeed there are $p+q$ simple roots and each has a local holomorphic
inverse. Its total space is the sphere with finitely many points
removed, hence connected.

Start at a point of $W\setminus\overline K$ outside $\Sigma$ on the
original annular branch. Join it to a sufficiently large $z_*$ by
a path in $E\setminus\Sigma$. Such a path exists since deleting
finitely many points from a connected plane domain preserves path
connectedness. Its lift cannot cross $|t|=a$, whose image lies on
$\partial K$. Throughout this lift $V=U\circ F$ by real analytic
continuation in $F^{-1}(E)$. At the endpoint the lift is one of the
$p$ roots near infinity. A large circle based at $z_*$ lies entirely
in $E\setminus\Sigma$ and cycles those $p$ roots. This follows by
taking a local $p$-th root of $1/F$ at infinity. When $q>0$ the
same circle cycles the other $q$ roots near zero. Thus **all $p$
outer branches** $t_i(z)$ give the same function $V(t_i(z))=U(z)$
in a neighborhood of $z_*$. Only this step needs a path past $A$.

Call two roots over an ordinary value equivalent if their local
functions $V(t_i(z))$ agree on a neighborhood of that value.
Continuation along any path in $\mathbb C\setminus\Sigma$ preserves
the equivalence in both directions, by Section 2 and the identity
theorem. This comparison no longer needs a physical path avoiding the
obstacles. Connectedness of the covering implies that loops can send
any one root to any other, so every class has the same size.

Suppose first that $q>0$. The class of the outer roots is preserved
by the large circle. If it contains even one inner root, it contains
all of them. In that event the local functions give a single-valued
Helmholtz solution on $\mathbb C\setminus\Sigma$, by conformal change
of variables in (4). It is bounded near each point of $\Sigma$,
because preimages of a compact set of finite values stay in a compact
subset of the punctured plane. Every such puncture is removable.
Indeed in a disk about the puncture the angular Fourier coefficients
of a bounded solution have no singular $Y_{|m|}$ part, including the
logarithm for $m=0$. On a sufficiently small circle the regular
$J_{|m|}$ parts are precisely the Fourier coefficients of the regular
interior Dirichlet solution, by taking the radius below the first
Dirichlet resonance. This gives the extension. The entire solution
agrees with $U$ in $E$ by continuation. Subtracting the plane wave
gives an entire outgoing solution, hence zero. This contradicts (3).

It follows that the class of outer roots contains exactly those $p$
roots and all other classes have size $p$. For ordinary $F(t)$ set

$$
 G(t)=\prod_{s\ \mathrm{equivalent\ to}\ t} s ,
 \tag{6}
$$

where the product is over roots of $F(s)=F(t)$. This is a
single-valued holomorphic function of $t$ because the class is
transported along with the distinguished root $t$. Both $G$ and
$1/G$ stay bounded near the finitely many omitted points in the
punctured plane. Thus $G$ extends holomorphically there without zeros.
For $t$ large each factor is an outer root of magnitude comparable to
$|F(t)|^{1/p}$, hence to $|t|$. For $t$ small each factor is an
inner root of magnitude comparable to $|F(t)|^{-1/q}$, again to
$|t|$. Consequently $G(t)/t^p$ is bounded at zero and infinity and
is a nonzero constant on the sphere. Equivalent roots have identical
products, so they have identical $p$-th powers. A class contains $p$
distinct roots and must therefore consist of all $\omega t$ with
$\omega^p=1$. This forces $F(\omega t)=F(t)$ identically. Injectivity
on the annulus implies $p=1$.

If $q=0$, all roots are outer roots. We obtain the same single-valued
solution, bounded at all finite exceptional values except possibly
$F(0)$. If $F(t)-F(0)$ has a nonzero root, each nearby value has a
preimage near that root, by the open mapping theorem. This supplies
the missing bound and gives the same contradiction. Otherwise
$F(t)=a_0+a_pt^p$ and annular injectivity again implies $p=1$.

## 4. A single exterior branch

When $p=1$, (5) and openness imply that $F$ maps $|t|>a$ conformally
onto $\mathbb C\setminus\overline K$. Indeed no point there can map
to $\partial K$ without also mapping nearby points into $K$. Hence
$V\circ F^{-1}$ solves Helmholtz on the entire exterior of $K$,
including across $A$. It agrees with $U$ on $E$, is bounded by
regularity on compact sets up to the inner wall and by (3) at
infinity, and vanishes at the two levels.

For $q\ge2$ this contradicts the
[Fourier commutator theorem for two exterior levels](../scratchpad2/finite-level-commutator.md).
Its hypothesis is exactly a map with one positive power of degree
one and a last negative power of order at least two, univalent and
regular on the closed exterior of the smaller level. It excludes
every nonzero bounded solution with the two Dirichlet traces.

For $q=0,1$ write $a_{-1}=0$ in the polynomial case. The coefficient
in (4) is

$$
 k^2\left(|a_1|^2e^{2s}+|a_{-1}|^2e^{-2s}
       -2\Re(a_1\overline{a_{-1}}e^{2i\theta})\right).
$$

Expand in the orthonormal periodic eigenfunctions of
$-\partial_\theta^2+2k^2\Re(a_1\overline{a_{-1}}e^{2i\theta})$.
Its eigenvalues tend to infinity. When an eigenvalue exceeds the
maximum of $k^2(|a_1|^2e^{2s}+|a_{-1}|^2e^{-2s})$ on the original
interval, multiplying the radial equation by the conjugate
coefficient and integrating with the two zero endpoints shows that
coefficient vanishes. It stays zero for all $s$ by ODE uniqueness.
Hence $v(s,\cdot)$ lies in a fixed finite-dimensional space.

But as $s\to\infty$ equation (3) gives, uniformly in angle,

$$
 v(s,\theta)=\exp\!\big(ikd\cdot(a_0+a_1e^{s+i\theta})\big)+o(1).
$$

The exponential tends weakly to zero in $L^2(0,2\pi)$. For smooth test
functions remove short intervals around the two stationary angles,
integrate by parts on the rest, then let the removed lengths tend to
zero. Density gives the general case. The norms tend to $\sqrt{2\pi}$,
which is incompatible with weak convergence to zero in a fixed
finite-dimensional space. This proves (2).

## 5. Approximation while preserving the four eigenfunctions

**Corollary.** Near the circular crossing of orders $1,20$ at $k=1$
from [Sections 2 and 3 of the annulus construction](two-prescribed-annulus.md),
consider triples $(a,b,F)$ with radii close to the crossing radii and
$F$ holomorphic on a fixed larger annulus and close to the identity
in $C^2$ on a closed collar of both circles and the intervening
annulus. Among the triples for which the Dirichlet eigenspace at
$1$ has dimension four, those satisfying (2) for **every** common
$A$ and **every** plane wave at **every** frequency are dense in
this topology. They can be chosen with $p>1$.

To see this, identify each shell with the reference annulus by
affine rescaling of log radius followed by $F$. In these coordinates
the Dirichlet and mass forms depend continuously differentiably on
the two radii and the map in the indicated norm, with the moving
circles strictly inside the collar. Project a fixed basis onto the
isolated cluster of four eigenvalues by a resolvent contour and
orthonormalize in the mass form. The resulting real symmetric
four-by-four Dirichlet matrix $M$ is continuously differentiable.
Indeed the form inverses on the contour depend differentiably by
the inverse operator identity, and the Gram matrix stays positive
definite. The condition is exactly $M=I_4$ since the remaining
spectrum stays away from $1$.

Use the two radii and eight fixed Laurent variations producing at
the reference circles the outer sine and cosine displacements of
orders $2,19,21,40$ with zero inner displacements. The derivative
of $M$ in these ten variables is invertible by the cited calculation.
It stays invertible in a neighborhood. Given a triple in that
neighborhood with $M=I_4$, truncate its Laurent series on the collar.
The truncations converge in $C^2$ there. Add a nonzero monomial of
degree higher than the truncation and all the controls, with norm
tending to zero. The implicit function theorem at the given triple
provides corrections in the ten variables tending to zero that
restore $M=I_4$ exactly. The high monomial survives, and injectivity
and regularity persist on a neighborhood of the closed shell. This
proves the assertion, using only Sections 2 and 3 for the exclusion.

**Outcome.** The finite Laurent construction succeeds for regular
inputs on any preassigned disk. No placement of common exterior
obstacles can convert even one of the matching fields on these
fixed walls into a physical plane-wave experiment. The density
statement retains the exact multiplicity while varying the walls.
It supplies no uniform positive lower bound on the difference of
patterns as the walls vary. In particular we cannot pass the strict
inequality to a limit with an infinite Laurent series. Section 2
still works for maps holomorphic on the punctured plane, but the
finite set of inverse branches in Section 3 was essential to (6).
