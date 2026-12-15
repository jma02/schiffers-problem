# Two waves chosen in advance and a small analytic part of the boundary

Let $\mathcal K$ be a compact family of bounded nonempty planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. We use the usual $C^2$ topology of embedded boundaries. Explicitly, from every sequence we can extract a subsequence converging to an admissible obstacle in the family, with the same finite number of disjoint boundary curves along the subsequence and regular parametrizations converging in $C^2$ after labeling. The material need not be connected.

Write $A(D)$ for the relatively open subset of $\partial D$ where the wall is real analytic, and $|A(D)|$ for its arclength, summed over all components. Define $L(D)$ by
$$
       L(D)=
       \begin{cases}
          |A(D)|,&\partial D\text{ is }C^\infty,\\
          |\overline{A(D)}|,&\text{otherwise}.
       \end{cases}                                                 \tag{1}
$$
The closure in (1) is on the wall. No uniform bounds on derivatives of order higher than two are required, even in the first case.

**Theorem.** Given $0<k_-\le k_+<\infty$ and $\sigma>0$, there is an $\epsilon=\epsilon(\mathcal K,k_-,k_+,\sigma)>0$ with the following property. For
$$
        D\in\mathcal K,\quad L(D)<\epsilon,\qquad
        k_-\le k\le k_+,\qquad
        d_1,d_2\in S^1,\quad |\det(d_1,d_2)|\ge\sigma ,
$$
let $D'$ be **any** bounded admissible planar sound-soft obstacle with $C^2$ boundary and connected exterior. Then
$$
       u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
               \quad(\hat x\in S^1,\ j=1,2)
                   \quad\Longrightarrow\quad D=D'.                \tag{2}
$$
The directions are fixed before any data are taken. There is no compactness or size condition on the competitors. Equivalently, a sequence of counterexamples with the indicated wavenumber and direction bounds and $L(D)\to0$ cannot have true obstacles converging in $C^2$ to an admissible obstacle. This conclusion does not assume that the limit has little analytic boundary. The limit could be a disk.

The earlier [Green function argument](../scratchpad2/green-heights-and-arbitrary-planar-walls.md) proves uniqueness for one direction if the true wall has no analytic arc. Here we need a uniform estimate for a pair of nonparallel directions when analytic arcs are present. We obtain it on the complexification of a common physical zero arc, then use it even when the competitor boundaries have no smooth limit.

## 1. Uniform estimates for the true obstacles

Suppose the theorem fails. Take a sequence $D_n,D_n',k_n,d_{1n},d_{2n}$ as in the statement with $D_n'\ne D_n$ and $L(D_n)\to0$. Pass to a subsequence with $D_n\to D$, $k_n\to k>0$ and both directions converging. Write $E_n,E$ for the exteriors of $D_n,D$. All uniform estimates below concern this subsequence. We include the estimates that prevent a hidden dependence on the competitors.

The true walls have a common bound on length, a uniform tubular radius and interior tangent disks of a fixed positive radius. These follow from the regular $C^2$ convergence, local graph charts and positive separation away from each chart in the limiting embeddings. In each material component fix a common interior point $a_j$ with a disk of radius $2r_j>0$ in the component. One can join $a_j$ to every point of that component's wall along paths of uniformly bounded length which stay at fixed positive clearance up to a final inward normal segment traversed outwards. Indeed remove a thin common collar, use finitely many paths in the connected remaining core of the limiting component and transport by the normal graph deformations. The collars can be chosen so that the cores are connected by the tubular retraction.

The two physical total fields of $D_n$ converge on compact fluid subsets to those of $D$. Their wall normal derivatives are uniformly bounded and the scattered fields are uniformly $O(|x|^{-1/2})$ at infinity. Here are details of the standard compactness argument. Enclose all walls in a fixed circle with positive clearance. On its exterior impose the exact outgoing condition on the scattered part. On the circle of radius $R$ its map from trace to radial derivative has Fourier multipliers
$$
          k_n (H_j^{(1)})'(k_n R)/H_j^{(1)}(k_n R),\qquad j\in\mathbb Z .
$$
These are $-|j|/R+O(1)$ uniformly in the compact wavenumber interval by the fixed-argument large-order Bessel expansions. The finitely many low modes are continuous since the two real Bessel functions have no common positive zero. Hence the maps converge in the norm from $H^{1/2}$ to $H^{-1/2}$ by truncating the bounded remainder. Pull the bounded fluid regions to the limit by $C^1$ diffeomorphisms converging to the identity and fixed near the circle. In the weak formulation with zero inner trace the operators converge in norm on $H^1$ to its dual. The limiting operator is invertible. Indeed the gradient form plus the boundary multiplier $|j|/R$ is coercive after adding the volume $L^2$ form. The remaining volume and boundary terms are compact by compact embedding and the compact trace into $L^2$ on the circle. The kernel is zero by exterior Dirichlet uniqueness. The prescribed outer forcing is the incident radial derivative minus the outgoing map applied to the incident trace, hence converges. This proves uniform $H^1$ bounds and convergence. Local boundary $W^{2,q}$ estimates on the uniformly $C^{1,1}$ charts, with $q>2$ and the planar $H^1$ bound in every finite $L^q$, give the asserted uniform conormal bound. The outgoing single layer representation now gives the uniform decay at infinity. Interior convergence also holds on small fixed complex neighborhoods of compact real fluid patches. For example, represent the fields by Green's formula on a circle interior to the fluid, use interior derivative convergence there, and complexify the kernels on a smaller disk.

Let $g_n$ be the exterior Green function with pole at infinity, zero on the wall and $g_n(z)=\log|z|+O(1)$ at infinity. Use $g$ for the limit obstacle. Comparing with the fixed interior disks and a fixed containing disk gives
$$
                |g_n(z)-\log(1+|z|)|\le C,\qquad z\in E_n .
                                                                    \tag{3}
$$
At any wall point comparison with its interior tangent disk gives $g_n(z)\le C\operatorname{dist}(z,\partial E_n)$ near the wall. Thus $g_n\to g$ with derivatives on compact subsets of $E$ by harmonic compactness and uniqueness. Indeed a subsequential limit vanishes on the wall, and its difference from $g$ is bounded also at infinity, a removable point for the difference.

For poles $x$ in a fixed compact subset of $E$, harmonic measure on $\partial E_n$ has density bounded uniformly with respect to arclength. At each wall point compare the Green function with pole $x$ to that for the exterior of the interior tangent disk. Both vanish at the touching point and the disk exterior has the larger Green function. The normal derivative bound follows from its explicit Poisson kernel, bounded uniformly since the pole has positive clearance from the disk. Equivalently use inversion to the bounded disk for this comparison. Harmonic measure here is the solution of the bounded Dirichlet problem, with infinity removable.

## 2. A bound on the normal derivative at a joint zero arc

Suppose a real analytic arc in $E_n$ is a common zero of the two total fields. At a regular point $x$ on it in a fixed compact subset of $E$, assume its complexification has a holomorphic parametrization
$$
              t\longmapsto (z(t),w(t)),\qquad
              w(t)=\overline{z(\bar t)},\quad z(0)=x,\qquad |t|<r
$$
lying in $E_n\times E_n^*$, on the lift of the physical identities. Here $E_n^*=\{\bar z:z\in E_n\}$, and the two entries on the left stand for $x_1+i x_2,x_1-i x_2$ continued independently. Suppose $z'(0)\ne0$. We prove
$$
              |\partial_\nu g_n(x)|\ \le\
                   \frac{C}{r |z'(0)|}\, L(D_n)^{1/2},            \tag{4}
$$
where $\nu$ is either unit normal to the arc. We use this with regular parametrized disks of fixed positive radius. The constant depends on the true sequence and the compact subset, uniformly in the particular arc.

As in [Section 1 of the Green function argument](../scratchpad2/green-heights-and-arbitrary-planar-walls.md), continue on the product of the universal covers of $E_n,E_n^*$, complexifying each real and imaginary part separately. Normalize the irreducible joint curve through the chosen physical germ. Its universal cover is a disk, since one of the functions $1/(z-a_1)$ is bounded and nonconstant there. Use the lift through $x$ as center. Denote its projection functions by $z,w$ again. The parametrized germ lifts to the disk, with derivative at zero bounded by $1/r$ by Schwarz's lemma, using the regular parametrization or the lifting property of normalization at crossings. For clarity, the parametrized disk lifts first to the product covers by simple connectivity, then to the normalization of the component it follows by holomorphic continuation, then to its universal cover.

On this unit disk put
$$
        H=g_n(z),\qquad J=g_n(\bar w),\qquad
        u_j=\log((z-a_j)/r_j),\quad v_j=\log((w-\bar a_j)/r_j).
$$
Take conjugate initial logarithms with bounded imaginary parts at the center. Their real parts are positive. Write
$$
        P=\sum_j\big(\log|1+u_j|+\log|1+v_j|\big).
$$
This nonnegative harmonic function has uniformly bounded $L^2$ means on circles about zero. Indeed each holomorphic logarithm of $1+u_j$ or $1+v_j$ has imaginary part in $(-\pi/2,\pi/2)$ and bounded center value. The real and imaginary parts minus their means have equal mean squares, by integrating the square of the centered holomorphic function.

The two directions give the uniform estimate
$$
                         |H-J|\le C+ C P .                        \tag{5}
$$
Here are the details. Identify a direction with the complex number $\delta=d_x+i d_y$. The two reciprocal incident exponentials for it have larger modulus $\exp(k_n|\Im(\bar\delta z+\delta w)|/2)$. Each scattered term, including the continued physical conjugate, is bounded in modulus by
$$
        C\left(1+\sum_j (|u_j|+|v_j|)\right)
                              \exp(C e^{(H+J)/2}).
$$
Indeed in the single layer the Hankel kernel is an entire regular part plus an entire coefficient times the continued logarithm of $(z-y)(w-\bar y)$ for a wall point $y$. The order-zero Bessel series bounds the two entire functions by $C\exp(C\sqrt{|(z-y)(w-\bar y)|})$. For example the series in the squared argument has denominators $(l!)^2$, with at most a harmonic sum multiplying the regular coefficients. Apply (3). Compare the imaginary parts of the logarithms with those for the fixed $a_j$ by the core paths of Section 1. On the core the argument change is bounded by length divided by clearance. On the final straight segment it is at most $\pi$. The real logarithmic singularities are uniformly integrable on the walls by the uniform graph charts, since arclength in a disk of small radius $t$ is at most $C t$. At large distance the real logarithms grow at most like $C+\Re u_j+\Re v_j$. Use the uniform conormal and length bounds. This proves the scattered estimate on the whole lift from the physical center, including all windings.

At joint zeros the incident moduli are bounded by these same expressions. Taking logarithms gives
$$
     |\Im(\bar\delta z+\delta w)|\le C(e^{(H+J)/2}+1+P)
$$
for each prescribed direction. The linear map of the real and imaginary parts of $z$ to $(\Im(\bar\delta_1 z),\Im(\bar\delta_2 z))$ has determinant of modulus at least $\sigma$. The corresponding map for $w$ also does. It follows from (3) that
$$
           e^H\le C(e^J+e^{(H+J)/2}+1+P),
                  \qquad e^J\le C(e^H+e^{(H+J)/2}+1+P).
$$
In the first inequality absorb the mixed term using $C\sqrt{e^H e^J}\le e^H/2+C^2 e^J/2$, and do the reverse in the second. Since $H,J\ge0$, taking logarithms proves (5). This step uses nonparallel directions.

By (5), $H-J$ is the Poisson integral of an $L^2$ density of uniformly bounded norm, namely its radial limits. We next bound the measure of the support up to null sets. Almost every radius has finite limits in both coordinates, by the bounded nonzero analytic reciprocals $1/(z-a_1)$ and $1/(w-\bar a_1)$ and boundary uniqueness. Both limits cannot belong to the open fluids. Otherwise the tail lifts to one ordinary product chart and converges in that chart. Local properness of the normalization and finite fibers give convergence to an interior point of the normalized curve, since the tail cluster set is connected. An evenly covered neighborhood then contradicts approach to the unit circle. If both limits are on walls the density is zero.

At a wall limit with the opposite coordinate free, every neighborhood of the wall point contains an analytic subarc by the [one-free-coordinate theorem](../scratchpad2/finite-wall-free-characteristic.md). Thus the wall endpoint belongs to $\overline{A(D_n)}$. For smooth $D_n$ we can replace this by $A(D_n)$ up to a countable exceptional set by the [isolation and counting theorem](isolated-contacts-and-analytic-continuation.md), using clearances $1/l$ for all positive integers $l$. The exceptional endpoints have zero harmonic measure.

To check the resulting measure bound on the unit circle, for any nonnegative continuous function on the wall take its bounded Dirichlet extension to the exterior and compose with $z$ or $\bar w$. Its circle mean equals its value at $x$. By Fatou's lemma, integration over the radii ending on that wall is bounded by this same value. Hence the projected measure of these radii is dominated by harmonic measure at $x$, also on Borel sets by regularity. By Section 1 the normalized circle measure where the density can be nonzero is at most $C L(D_n)$. Cauchy–Schwarz now bounds its $L^1$ norm by $C\sqrt{L(D_n)}$. Differentiating the Poisson integral at the center gives the same bound, up to a constant, for $|\nabla(H-J)(0)|$.

Pull this estimate back by the lift of the parametrized disk. At $t=0$ its imaginary-direction derivative is the derivative of $g_n(z(t))-g_n(z(\bar t))$, of modulus $2 |z'(0)|\,|\partial_\nu g_n(x)|$. This proves (4).

## 3. Passing to a limit without controlling the competitor boundaries

Let $G_n$ denote the unbounded component of the common exterior of $D_n,D_n'$, and put
$$
                            O_n=E_n\setminus\overline{G_n}.
$$
The regions $O_n$ lie in a fixed large disk. Indeed the uniform decay from Section 1 precludes total zeros of $D_n$ outside such a disk. If $D_n'$ extended farther, a point of maximal distance on $D_n'$ would be exposed to $G_n$ outside that disk, and exterior equality by Rellich uniqueness would give a zero there.

For all sufficiently large $n$ the set $O_n$ is nonempty. Otherwise $D_n'\subseteq D_n$ and the common exterior is $E_n$. Every point of contact of their walls is then a same-sided tangency, so the walls coincide locally by the [contact argument](../scratchpad/contact-audit.md). Hence on each connected component of the true wall they either coincide throughout or are disjoint. If all are shared, connectedness of the competitor exterior precludes a missing piece of material enclosed by a shared boundary. Thus some whole true component wall lies in the competitor fluid. The competitor field is analytic across it and zero on it. Such a $C^2$ curve is real analytic everywhere. To see this even at a zero of higher order, use any nontrivial real quadrature. Its first nonzero homogeneous term is harmonic, whose angular zeros are simple. After division by that power of the signed radial variable the analytic implicit function theorem continues the tangent branch through the point. The curve follows that branch by its tangent. This gives an analytic component of length bounded below by the regular convergence, contradicting $L(D_n)\to0$.

Every point of $\partial O_n\cap E_n$ lies on the competitor wall on the frontier of $G_n$, so both physical fields of $D_n$ vanish there. They also vanish on the rest of $\partial O_n$. Thus
$$
                            |O_n|\ge c_0>0 .                      \tag{6}
$$
For instance, on a nonempty component any nontrivial real quadrature is a nonzero Dirichlet eigenfunction with eigenvalue $k_n^2$. It belongs to $H^1_0$ there by truncation at positive and negative levels away from zero, since the continuous trace vanishes and the field has bounded gradient on the bounded fluid region. Apply the planar Faber–Krahn inequality with $k_n\le k_+$. This argument also works for irregular intersections of the two walls. See [the eigenfunction argument](two-prescribed-eigenspaces.md).

Choose the real part $u_n$ of the first total field and its limit $u$ on $E$. The limit is nontrivial by the incident asymptotics. Write $Z_u=\{x\in E:u(x)=0\}$. This analytic zero set has area zero and only locally finitely many critical zeros, by the same leading harmonic polynomial argument. On every connected compact fluid ball disjoint from $Z_u$ the indicator of $O_n$ is eventually constant in space, since $u_n$ is bounded away from zero there. By diagonal extraction over a countable basis of such balls, these indicators converge on $E\setminus Z_u$ to a locally constant function taking values zero and one. Denote its one set by $O$. By convergence of the true walls, points in the interior of $D$ eventually lie outside $O_n$. Dominated convergence on the fixed large disk gives $|O|\ge c_0$ by (6).

Consider a regular point of $Z_u$ at which the two neighboring sides have different limiting indicators. Take a small rectangular chart with one coordinate transverse to $Z_u$. For all large $n$, the only zeros of $u_n$ there form one regular graph converging in $C^1$ to the limiting graph. The two sides have different indicators, by testing one small ball in each. The entire graph in a smaller rectangle is therefore in $\partial O_n\cap E_n$, since the indicator is constant on each connected side. In particular **both complex total fields vanish on it**. The values on $Z_u$ itself were never used to define $O$.

By the complex interior convergence of Section 1 and nonzero transverse derivative, the implicit graphs have holomorphic parametrizations on a common complex disk centered at the chosen longitudinal coordinate. One may fix a small circle in the transverse variable isolating the simple root of the limit, then use uniform convergence and the contour root formula for the whole small parameter disk. The real derivatives of the parametrizations have norm at least one when using the longitudinal coordinate. These disks lie in the local product of the fluids after shrinking since the point has positive clearance. The complexifications of the four zero identities hold by the identity theorem. Thus (4) applies with uniform constants. Letting $n\to\infty$ proves
$$
                  \partial_\nu g=0
       \quad\text{on every regular interface of }O\text{ in }E .   \tag{7}
$$

In particular for every smooth compactly supported test function $\varphi$ in $E$,
$$
                         \int_O \nabla g\cdot\nabla\varphi=0 .     \tag{8}
$$
Indeed away from critical zeros of $u$ use harmonicity and integrate by parts on the two sides of each regular arc. Either the indicators are the same or the boundary term vanishes by (7). Use a partition of unity and then cut out disks of radius $\eta$ about the finitely many critical zeros near the support. The error from the cutoff gradients is $O(\eta)$ by boundedness of $\nabla g$ there. This proves (8) without any regularity of a limiting competitor.

Test (8) with $(g-\epsilon_0)_+$ times a smooth cutoff equal to one on a neighborhood of the large disk containing $O$. This is an admissible test by approximation since $\epsilon_0>0$ and $g$ vanishes continuously on the wall. Hence
$$
                      \int_{O\cap\{g>\epsilon_0\}}|\nabla g|^2=0 .
$$
Send $\epsilon_0$ to zero. The positive-area open set $O$ would force $g$ constant in the connected exterior, impossible at infinity. This contradiction proves (2).

## 4. A local form and an example with dense analytic arcs

**Corollary.** For every fixed admissible $C^2$ obstacle $D_0$ and the same frequency and angle bounds there are a $C^2$ neighborhood of $D_0$ and an $\epsilon>0$ for which (2) holds for every true obstacle $D$ in that neighborhood with $L(D)<\epsilon$. Indeed if this failed there would be counterexamples with $D_n\to D_0$ and $L(D_n)<1/n$. The sequence together with its limit forms a compact family, contradicting the theorem.

Here is an example where the distinction between the two lines of (1) matters. Take a real analytic simple closed wall $\gamma$ parametrized by arclength on a circle of length $l$. Let $\nu$ be its analytic unit normal. For each $n$ choose an open dense subset $U_n$ of the parameter circle of length less than $\min(l/2,1/n)$, by taking intervals of summably small lengths about a countable dense set. On each connected interval $(a,b)$ of $U_n$, in a lifted coordinate if necessary, put
$$
          f_n(t)=\frac1n \exp\left(-\frac1{t-a}-\frac1{b-t}\right)
$$
and set $f_n=0$ elsewhere. This is smooth and flat on the complement. Indeed every fixed derivative inside the intervals is bounded by $C_{j,M} n^{-1}\operatorname{dist}(t,U_n^c)^M$ for every $M$, by absorbing the polynomial factors in the two exponentials. Extending the derivatives by zero gives the successive derivatives on the whole circle by difference quotients. In particular $f_n\to0$ in $C^2$.

For large $n$ the normal graph $\gamma+f_n\nu$ bounds an admissible obstacle. Its analytic set corresponds exactly to $U_n$. On the complement an analytic wall would give an analytic graph in the local analytic normal coordinates of $\gamma$, since the tangents agree. The graph would vanish identically near that point by flatness, contradicting density of $U_n$. The analytic portions have total length $O(1/n)$ by the uniform speed bound, but their closure is the entire wall. The corollary gives uniqueness for these obstacles for all sufficiently large $n$, against arbitrary admissible competitors and uniformly for the stated ranges of $k,d_1,d_2$.

**What worked and what remains.** The two independent directions bound the Green function difference in $L^2$, so a set of small arclength cannot carry a fixed normal derivative on an interior zero arc of fixed size. A limiting region of positive area supplies enough such arcs to give the contradiction. This is an existence proof for the threshold. It supplies neither a numerical value nor a threshold independent of the compact family. Opposite directions are not covered because the two real linear maps in Section 2 then have rank one. A wall with an unrestricted amount of analytic boundary is still outside this argument.

The [algebra checks](check_short_analytic_boundary.py) verify both direction matrices, the absorption estimate and the normal derivative identity. The compactness and boundary arguments are proved above.
