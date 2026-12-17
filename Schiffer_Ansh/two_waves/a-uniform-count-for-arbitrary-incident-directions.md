# A uniform count for arbitrary incident directions with only one obstacle enclosed

**Theorem.** Fix $n\ge2$, $k>0$ and $R>0$. There is a finite integer $N=N(n,kR)$ with the following property. Let $D$ be any sound-soft obstacle contained in a ball of radius $R$ and $H$ any other admissible sound-soft obstacle. If
$$
 u_D^\infty(\hat x,d_j)=u_H^\infty(\hat x,d_j)
     \quad\text{for every }\hat x\in S^{n-1},\qquad j=1,\ldots,N,
$$
for **any** distinct unit directions $d_1,\ldots,d_N$, then $H=D$.

The obstacles are bounded nonempty open sets with $C^2$ boundary and connected exterior. Their material may have several components. There is no bound on the number of components, no separation condition on directions, no restriction on the measured patterns and **no enclosure assumption on $H$**. In particular the directions need not lie on one great circle. The proof gives finiteness, not the assertion $N=2$.

Translate and scale to $k=1$ with $D\subset B_a=B_a(0)$, where $a=kR$ in the original variables. All constants below may depend on $a,n$. We give a self-contained argument including the translation step of [the great-circle proof](a-uniform-number-of-directions-on-any-great-circle.md). We write $U(P)=P+w(P)$ for the total field of $D$ for an entire incident solution $P$, with $w(P)$ outgoing. Extend $U(P)$ by zero through the material. Thus $w(P)=-P$ there.

## 1. The region where the obstacles differ

Suppose $H\ne D$. Let $G$ be the unbounded component of their common exterior. If $H\subset D$, a nonempty component of $D\setminus\overline H$ lies in $B_a$. The total fields of $H$ for the matching directions restrict to Dirichlet eigenfunctions there with eigenvalue one, since they vanish also on $\partial D$ by exterior equality. Their number is bounded by the number of Dirichlet eigenvalues of $B_a$ at most one by zero extension and the min–max principle.

In the remaining case there is an interior point of $H$ outside $\overline D$, by regularity of the domains. Take a component $\Omega$ of
$$
                  (\mathbb R^n\setminus\overline D)\setminus\overline G
$$
containing such a point. It is bounded. Every $U(P)$ for a linear combination of matched plane waves restricts to a Dirichlet eigenfunction at one on $\Omega$ or is zero. Indeed Rellich's lemma and unique continuation give exterior equality on $G$. A boundary point of $\Omega$ in the exterior of $D$ is on $\partial H$ and approached from $G$, so the trace vanishes there as well as on the native boundary. The zero values and continuity give membership in $H^1_0(\Omega)$ even if $\Omega$ is irregular. Truncate the positive and negative parts of each real component above a positive level to obtain compact support and let the level decrease to zero. The same argument applies in the contained case above. The restrictions for distinct directions are complex linearly independent, since a relation continues throughout the owner's connected exterior and then the incident sum decays. Averaging the squared modulus on a ray separating the frequencies forces every coefficient to vanish.

A second fact about this same $\Omega$ is essential. If $f,g\in H^1_0(\Omega)$ solve $-\Delta f=f$ and $-\Delta g=g$, then for every real unit vector $v$,
$$
                          \int_\Omega\bar f\,\partial_v g=0 .        \tag{1}
$$
Indeed $(v\cdot x)g$ belongs to $H^1_0(\Omega)$ by boundedness. Apply $-\Delta-1$ to this product in distributions to get $-2\partial_v g$, then test against $f$ and use the weak equation for $f$. No integration over a possibly irregular boundary is required.

## 2. A subspace with controlled scattering

Let $l$ be the number of Dirichlet eigenvalues of $B_a$ at most one, counted with multiplicities. Assume we have at least
$$
                              m=4l+1
$$
matched directions, since otherwise there is already a uniform bound on their number. Fix any $m$ of them. Write $V$ for the complex span of their incident waves, with norm $\|P\|_0=\|P\|_{L^2(B_1)}$. It has dimension $m$. This choice of $m$ is only for the estimates.

We will use the following compactness for these incident sums. Unit-norm sums form a precompact family for smooth convergence on every compact set, uniformly in the $m$ distinct directions. Indeed in coordinate $x_b$ a sum solves
$$
             \prod_{j=1}^m(\partial_b-i d_{j,b})P=0 .
$$
For this one-variable ordinary differential equation use the basis with initial derivative vectors of orders zero to $m-1$ equal to the standard basis. It depends continuously with all derivatives on the frequencies, including collisions, by the companion matrix exponential. Products over the $n$ variables of these one-variable basis functions span all the sums since each exponential factors. The products are independent on a small cube about zero in $B_1$ by their mixed derivatives at zero. The smallest eigenvalue of their Gram matrix on that cube is bounded below by compactness of the frequency parameters. The expansion coefficients in this product basis are therefore bounded. This proves the assertion, and every limit is a nonzero entire Helmholtz solution by the unit normalization.

There is a complex subspace $W\subset V$ of codimension at most $l$ on which, for $M>a+5$ fixed, we have
$$
 \begin{aligned}
      \|w(P)\|_{H^1(B_M)}&\le C\|P\|_0,\\
      |w(P)(x)|+|\nabla w(P)(x)|&\le
           C\|P\|_0\,|x|^{-(n-1)/2}\qquad (|x|\ge M).
 \end{aligned}                                                     \tag{2}
$$
To see this, require $U(P)$ on $B_a$ to be orthogonal to the first $l$ Dirichlet eigenfunctions there. These are complex linear constraints on $P$.

Suppose the $L^2(B_M)$ norms of the total fields on $W$ for unit inputs are unbounded along a sequence. Divide by these norms tending to infinity. The normalized incidents tend smoothly to zero on compact sets. On the free annulus $a<|x|<M$ interior estimates give smooth compactness on smaller annuli. On a sphere of radius $M-2$ pass to limits of the Cauchy data. The outgoing representation for the normalized scattered parts gives smooth convergence outside that sphere on compact subsets, including a neighborhood of $\partial B_M$. The limiting field there is outgoing. Its imaginary flux is zero, since before taking limits Green's formula for the total fields gives
$$
                    \Im\int_{\partial B_M}\bar U\,\partial_\nu U=0 .
$$
Consequently its far field vanishes, and Rellich's lemma and continuation give zero throughout $|x|>a$.

Inside $B_M$ the normalized zero extensions, denoted by $u$, have uniformly bounded $H^1$ norms by
$$
       \int_{B_M}(|\nabla u|^2-|u|^2)
                     =\Re\int_{\partial B_M}\bar u\,\partial_\nu u\to0 .
$$
Strong $L^2$ and weak $H^1$ subsequential convergence now give a unit limit supported in $\overline B_a$, hence in $H^1_0(B_a)$ on restriction. It is orthogonal to the first $l$ modes and has Rayleigh quotient at most one. This is impossible. The resulting uniform $L^2$ bound for the unscaled unit inputs gives (2) by the same interior estimates, outgoing representation and energy identity. In particular on any fixed larger ball the $H^1$ bound holds with a possibly larger constant.

Choose a real unit $v$ with $\min_j|d_j\cdot v|\ge c_{n,m}>0$. Such a uniform choice exists because the maximum of this minimum over $v$ depends continuously on the tuple of directions and is positive for every tuple, even with repetitions. A finite union of proper hyperplanes cannot cover the sphere. Write $T=\partial_v$ on $V$. It acts diagonally on the plane waves, with nonzero eigenvalues $i d_j\cdot v$. Its inverse obeys
$$
                          \|T^{-1}Q\|_0\le C\|Q\|_0 .
$$
Indeed the monic polynomial $\prod_j(t-i d_j\cdot v)$ annihilates $T$, has bounded coefficients and constant term bounded away from zero. Dividing its operator identity by $T$ expresses $T^{-1}$ as a bounded-coefficient polynomial in $T$ of degree at most $m-1$. The derivatives are controlled by the incident compactness just proved.

Work on the subspace
$$
                 Z=W\cap TW,\qquad \dim_{\mathbb C}Z\ge m-2l .     \tag{3}
$$
For each unit $Q\in Z$, both $Q$ and $P=T^{-1}Q$ belong to $W$. Put $f=U(Q)|_\Omega$ and $g=U(P)|_\Omega$. The crucial cancellation is
$$
                \partial_v g-f=\partial_v w(P)-w(Q)=:E .
$$
The identity (1) therefore gives
$$
        \|f\|_{L^2(\Omega)}^2=-\int_\Omega\bar f E,\qquad
        \|E\|_{L^2(B_M)}\le C,\quad |E(x)|\le C |x|^{-(n-1)/2}
                                          \quad(|x|\ge M).          \tag{4}
$$
For the estimates use the expression for $E$ in terms of the extended scattered fields. There is no estimate of the volume or diameter of $\Omega$ yet.

## 3. Which cubes can hold eigenfunction mass?

Tile space by unit cubes $C_b$ centered at $b\in\mathbb Z^n$, ignoring shared faces. Fix a sufficiently small $\delta>0$ depending only on $n$. Let $J$ count cubes with $|\Omega\cap C_b|\ge\delta$. This number is finite for each $\Omega$. We show that **every** Dirichlet eigenfunction $u$ at one on $\Omega$, extended by zero, satisfies
$$
 \|u\|_{L^1(\Omega)}\le 2\sqrt J\,\|u\|_{L^2(\Omega)},\qquad
 \sum_{|\Omega\cap C_b|<\delta}\|u\|_{L^2(C_b)}^2\le\tfrac14\|u\|_2^2 . \tag{5}
$$
For clarity all norms of zero extensions without domain subscripts in this section are on $\mathbb R^n$. Put $s_b=\|u\|_{L^2(C_b)}$. Test the weak equation with a smooth cutoff squared times $u$, the cutoff equal to one on $C_b$ and supported inside the cube with the same center and side three. Cauchy's inequality gives
$$
             \|u\|_{H^1(C_b)}^2\le C_n\sum_{|b'-b|_\infty\le1}s_{b'}^2 .
$$
Use $H^1(C_b)\subset L^p(C_b)$ with $p=2n/(n-2)$ for $n>2$, $p=4$ for $n=2$. On each cube with occupancy below $\delta$, Hölder gives
$$
      s_b\le C_n\delta^{1/2-1/p}
                 \left(\sum_{|b'-b|_\infty\le1}s_{b'}^2\right)^{1/2}.
$$
Choose $\delta$ so that the prefactor is at most $1/(2\cdot3^n)$. Squaring and summing over these cubes proves the second inequality of (5). Replacing the square root by the sum of neighboring norms and summing shows that at most half of $\sum_b s_b$ comes from these cubes. The other cubes contribute at most $\sqrt J\|u\|_2$. Since the sums are finite and $\|u\|_1\le\sum_b s_b$, this proves (5).

Apply (5) in (4) after splitting at any fixed $L>M$. The interior contribution is at most $C_L\|f\|_2$ by (2). The exterior contribution is at most $C L^{-(n-1)/2}\|f\|_1$. Thus, with the constant in the second term independent of $L$,
$$
           \|U(Q)\|_{L^2(\Omega)}\le C_L+C L^{-(n-1)/2}\sqrt J
                              \quad (Q\in Z,\ \|Q\|_0=1).           \tag{6}
$$

## 4. A lower bound on each of the counted cubes

For $b\in\mathbb R^n$ define $S_b Q(x)=Q(x+b)$ on $V$. The norm is still measured on $B_1(0)$. Its singular values occur in reciprocal pairs, since the antiunitary map $A Q(x)=\overline{Q(-x)}$ preserves $V$ and satisfies
$$
                         AS_b A=S_{-b}=S_b^{-1}.
$$
At least $(m+1)/2=2l+1$ right singular vectors therefore span a space where $\|S_b Q\|_0\ge\|Q\|_0$. This space intersects $Z$ nontrivially by (3). Choose a unit $Q_b\in Z$ in the intersection.

On a cube counted in $J$, incident compactness gives
$$
               \|Q_b\|_{L^2(C_b\cap\Omega)}\ge c>0 .                \tag{7}
$$
Indeed translate the cube and divide by $\|S_b Q_b\|_0\ge1$. If (7) fails along a sequence, the resulting sums have a subsequence converging uniformly on the centered cube to a nonzero analytic function. Its zero set has measure zero. Some fixed positive sublevel threshold has a sublevel set of measure less than $\delta/2$, contradicting convergence of the integrals to zero on sets of measure at least $\delta$. This argument uses no separation of the directions.

By (2) the norm of $U(Q_b)$ on the same portion of the cube is at least $c/2$ once $|b|$ exceeds a fixed constant. Let $P_1,\ldots,P_h$ denote any complex orthonormal basis of $Z$ for the incident norm. Although $Q_b$ was chosen separately on each cube, Cauchy's inequality gives
$$
                  |U(Q_b)|^2\le\sum_{j=1}^h|U(P_j)|^2 .
$$
At most $C_0$ cubes have centers below the fixed distance threshold. Summing and applying (6) yields
$$
      \frac{c^2}{4}(J-C_0)
       \le\sum_{j=1}^h\|U(P_j)\|_{L^2(\Omega)}^2
       \le 2m C_L^2+2m C^2 L^{-(n-1)}J .
$$
Choose $L$ once so the last coefficient of $J$ is at most $c^2/8$. This proves a bound on $J$ depending only on $a,n$.

Finally map the entire eigenspace at one on $\Omega$ to its integrals over the $J$ counted cubes, using zero extensions. This map is injective. Indeed if all the integrals vanish, the Poincaré inequality for the unit cube with zero mean gives
$$
        \sum_{|\Omega\cap C_b|\ge\delta}\|u\|_{L^2(C_b)}^2
                       \le\pi^{-2}\|\nabla u\|_2^2=\pi^{-2}\|u\|_2^2 .
$$
Here the first positive Neumann eigenvalue of the unit cube is $\pi^2$ by separation of variables. Combining with (5) forces $u=0$. Thus the number of matched directions is at most $J$ in the case treated. Together with the contained case and the case of fewer than $m$ matches this proves the theorem. $\square$

**What worked.** Using an incident field and its directional derivative exploits all three facts that the derivative stays in the incident span, differentiation between equal Dirichlet eigenfunctions has zero matrix elements, and the scattered corrections decay. The local estimate (5) permits a sum over the whole region without controlling its diameter.

**What did not suffice.** An estimate for the scattered correction in the entire exterior in $L^2$ does not follow from its far-field decay. Squaring the decay rate and integrating on each spherical shell leaves a constant per unit radial length. The gain in (6) instead comes from the $L^1$ norm of the eigenfunction. Neither the bound on $J$ nor the initial choice $m=4l+1$ shows that two directions suffice.

[Checks](check_arbitrary_direction_count.py) verify the equal-eigenvalue identity on a degenerate square mode, the polynomial inverse with colliding projected frequencies, a translated subspace calculation and the cube summation constants. They are separate from the uniform analytic estimates.
