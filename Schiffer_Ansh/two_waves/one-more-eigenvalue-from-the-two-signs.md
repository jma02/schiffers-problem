# One more eigenvalue from the positive and negative parts

Let $K$ be a bounded open convex set in $\mathbb R^n$, $n\ge3$. Assume only the true sound-soft obstacle is contained in $\overline K$. Use bounded $C^2$ obstacles with connected exterior, with no restriction on their number of components. Use coordinates $kx$ so the wavenumber is one, and count Dirichlet eigenvalues with multiplicities. With physical coordinates compare the eigenvalues with $k^2$.

Prescribe distinct incident directions $d_1,d_2$ and measure the complex far fields $F_1,F_2$ on the entire observation sphere. Put
$$
 P_z(x)=\Re(z_1 e^{i d_1\cdot x}+z_2 e^{i d_2\cdot x}),\qquad
 F_z=z_1 F_1+z_2 F_2,\qquad z\in\mathbb C^2 .
$$
We regard $\mathbb C^2$ as a real space of dimension four. Write
$$
 b_z(y)=\|P_z\|_{L^2(B_1(y))},\qquad b_z^*=\inf_{y\in\mathbb R^n}b_z(y).
$$

**Theorem 1.** Let $1\le r\le4$ and suppose
$$
                        \lambda_{r+1}(K)>1.                         \tag{1}
$$
There is $\epsilon>0$ depending only on $K,n,r$ with the following property. Suppose on a real subspace $L\subset\mathbb C^2$ of dimension $r$ we have
$$
                 \|F_z\|_2<\epsilon b_z^* \qquad (0\ne z\in L).      \tag{2}
$$
Then the two patterns determine the true obstacle against every admissible competitor. Here and below $\|\cdot\|_2$ on patterns is the sphere $L^2$ norm. In (2) one can instead use
$$
 \|F_z\|_2+\sup_{x\in\mathbb R^n}(1+|x|)
    \left|\int_{S^{n-1}} e^{ix\cdot\omega}\overline{F_z(-\omega)}\,dS(\omega)\right|
               <\epsilon b_z(0) \qquad(0\ne z\in L).                \tag{3}
$$
The integral is computed from the far field. Its weighted supremum is finite for smooth patterns by stationary phase since $n\ge3$.

For each fixed pair, $b_z^*$ and $b_z(0)$ are equivalent on the space of real incident fields. For nonopposite directions, the four real sine and cosine functions are independent on the unit ball, and translation only rotates the two coefficient pairs. In (2) it is enough to take the minimum over two independent phase rotations, a compact set. At opposition the real field has just one complex amplitude $z_1+\bar z_2$ and translation rotates that amplitude. Both strict tests require injectivity of $z\mapsto P_z$ on $L$. The thresholds are qualitative.

**Consequences.**

* For any fixed nonopposite pair, sufficiently small $\|F_1\|_2+\|F_2\|_2$ gives uniqueness if $\lambda_5(K)>1$. The smallness threshold is uniform away from both coincidence and opposition by compactness of the unit-ball Gram matrices. With one small plane-wave pattern, $\lambda_3(K)>1$ suffices for uniqueness from the pair, even at opposition. Use the two quadratures of the first wave.
* In a three-dimensional ball the fifth eigenvalue condition reads $kR<j_{5/2,1}=5.76345\ldots$. The fourth eigenvalue condition in the [earlier test](a-spectral-test-on-the-two-measured-patterns.md) reads $kR<j_{3/2,1}=4.49340\ldots$. Indeed the ground order is zero, the first order has multiplicity three, and the first zero at order two precedes the second radial zero $2\pi$. For the last comparison the spherical Bessel function of order two is positive near zero and negative at $2\pi$. The first zeros increase with angular order by the radial Rayleigh quotient.
* For $r=1$ we give a separate, angle-uniform $L^2$ test below. It includes a single small standing-wave combination at opposition.

The proof has two steps. We bound one sign of a real field by using the first $r$ eigenfunctions. Then we show that a region of disagreement outside $K$ cannot contain appreciable mass of a Dirichlet eigenfunction, even if its diameter diverges.

## 1. A bound on one sign

The following lemma works also in dimension two and for any bounded connected Lipschitz open set $K$ with connected exterior. Take $M$ so large that $\overline K\subset B_{M-5}(0)$. Consider a sequence of true obstacles $D_j\subset\overline K$. For each $j$, let real total fields $U_j(a)$ depend real-linearly on $a\in\mathbb R^r$, vanish on the material, and solve $(\Delta+1)U_j=0$ outside it. Extend them by zero. In the exterior of $\overline K$ assume
$$
                  U_j(a)=P_j(a)+H_j(a)+w_j(a),                      \tag{4}
$$
where $P_j,H_j$ are entire solutions bounded on every fixed ball uniformly for $|a|=1$, and $w_j$ is outgoing with uniformly bounded far field in $L^2$. The terms on the right can be complex. The sum is real.

**Lemma.** Under (1) there are unit $a_j$ for which $\|U_j(a_j)^+\|_{L^2(B_M)}$ is bounded, where $f^+=\max(f,0)$. For these choices $U_j(a_j)$ are bounded with all derivatives on compact subsets of the exterior of $\overline K$. If $H_j(a_j)$ tends locally to zero and the outgoing far field tends to zero in $L^2$, then $U_j(a_j)-P_j(a_j)$ tends smoothly to zero on those compact sets.

**Proof.** We first record how one sign controls the exterior. The spherical mean about zero of the outgoing term on $M-4<|x|<M+1$ is bounded by a constant times the far-field norm. Indeed rotation averaging gives a radial outgoing solution, a multiple of $s^{1-n/2}H^{(1)}_{n/2-1}(s)$ at radius $s$. Its coefficient is fixed by the mean of the far field. The same bound holds on any other fixed annulus enclosing $K$.

Now allow division of the entire field in (4) by any factor $t_j\ge1$ so that the positive part after division is bounded in $L^2(B_M)$. Write $V_j=U_j(a_j)/t_j$. On $M-4<|x|<M$ the identity $|V_j|=2V_j^+-V_j$ and the mean bound give an $L^1$ bound. Interior estimates give bounds on all derivatives on a smaller annulus. The outgoing representation on a fixed sphere there, after subtracting the two entire terms divided by $t_j$, gives the bounds beyond that annulus.

To propagate inwards, a ball centered at a point with bounded value and contained in $B_M\setminus\overline K$ has bounded integral of $V_j$. The spherical mean at every smaller radius solves the regular radial Helmholtz equation with initial value the center value and zero initial derivative. The positive part bound then controls the integral of $|V_j|$ on the ball. Interior estimates and a finite chain of balls give the claimed bounds throughout the connected exterior on compact subsets. If both $H_j/t_j$ and the outgoing far field divided by $t_j$ tend to zero, the outgoing representation passes to the limit from the smooth Cauchy data on the fixed sphere. Rellich's lemma and continuation show $V_j-P_j/t_j\to0$ locally smoothly there and throughout the exterior. All these assertions apply along arbitrary subsequences.

Suppose the minimum of the positive part norm over the coefficient sphere is unbounded. Pass to a subsequence on which the minimum tends to infinity. For **any** sequence of unit coefficients put
$$
       t_j=\|U_j(a_j)^+\|_{L^2(B_M)},\qquad f_j=U_j(a_j)^+/t_j .
$$
The preceding argument shows $V_j\to0$ smoothly on compact subsets outside $\overline K$, including a neighborhood of $\partial B_M$. Testing the equation with $V_j^+$ gives
$$
          \int_{B_M}(|\nabla f_j|^2-f_j^2)
                     =\int_{\partial B_M} f_j\,\partial_\nu V_j
                     \longrightarrow0 .                           \tag{5}
$$
This identity uses the zero material trace and the Sobolev chain rule, so no regularity of the nodal set is needed. Extracting a subsequence gives strong $L^2$ and weak $H^1$ convergence on $B_M$ to a nonnegative unit vector $f$ in $L^2$, supported in $\overline K$. Thus $f|_K\in H^1_0(K)$ and $\int_K|\nabla f|^2\le1$.

Let $\phi_1,\ldots,\phi_r$ be the first $r$ real orthonormal Dirichlet eigenfunctions of $K$, with $\phi_1>0$ inside. For all sufficiently large $j$ and every unit $a$, the inner product of $U_j(a)^+$ with $\phi_1$ on $K$ is positive. Otherwise the preceding compactness gives a nonnegative unit limit orthogonal to $\phi_1$. Use the continuous map
$$
 a\longmapsto
 \left(\frac{\langle U_j(a)^+,\phi_i\rangle}
              {\langle U_j(a)^+,\phi_1\rangle}\right)_{i=2}^r
                     \quad\text{from } S^{r-1}\text{ to }\mathbb R^{r-1}.
$$
By the [Borsuk–Ulam theorem](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2021/11/borsuk.pdf) some $a_j,-a_j$ have the same image. For $r=1$ this is automatic. Their positive parts are the two signs of a single field. Normalize them **separately** to unit $L^2(B_M)$ norm and take limits $f,g$ as above. They are nonnegative, have product zero almost everywhere by strong convergence, and their first $r$ projections are proportional with positive factor. For
$$
                  h=f-\frac{\langle f,\phi_1\rangle}
                               {\langle g,\phi_1\rangle}g
$$
we have $h\ne0$, orthogonality to all $r$ modes and $\int_K|\nabla h|^2\le\int_K h^2$. Indeed the gradients of two disjoint nonnegative Sobolev functions have zero inner product almost everywhere since each gradient vanishes on its zero set. This contradicts (1). The minimum is therefore bounded, proving the lemma by the exterior argument with $t_j=1$. $\square$

## 2. Controlling the regions of disagreement

Suppose Theorem 1 fails along a sequence with thresholds tending to zero. Choose real orthonormal coordinates $a$ on each $L$ for the norm $b_z(0)$. For $|a|=1$ the corresponding real incidents $P_z$ are uniformly bounded on compact sets. We will also use
$$
 b_z(y)\ge\frac{c_n}{1+|y|}b_z(0),\qquad
 \frac{P_z(y+\cdot)}{b_z(y)}\ \text{is precompact locally smoothly}. \tag{6}
$$
Here all directions are allowed to vary and $P_z$ is nonzero. To verify (6), replace the second direction by its negative and conjugate its coefficient if needed to make the dot product nonnegative. This changes only the representation of the real incident function. For distinct adjusted directions write $c$ for their half sum and $\tau e$ for their half difference, $|e|=1$. We have
$$
  P_z(x)=\Re\left[e^{ic\cdot x}
       \left(A\cos(\tau e\cdot x)+B\frac{\sin(\tau e\cdot x)}{\tau}\right)\right],
       \quad |c|\ge1/\sqrt2,\quad c\perp e .
$$
The four functions for the real coefficients of $A,B$ are independent, also at $\tau=0$ with quotient $e\cdot x$. Vary $c\cdot x$ first and then $e\cdot x$. Thus the unit-ball norm is uniformly equivalent to the coefficient norm by compactness. Coincident adjusted directions use $B=0$. Translation by $y$ transforms the coefficients up to a unit phase by the matrix
$$
 \begin{pmatrix}\cos(\tau t)&\sin(\tau t)/\tau\\
           -\tau\sin(\tau t)&\cos(\tau t)\end{pmatrix},\qquad t=e\cdot y .
$$
The inverse uses $-t$ and has norm at most $2+|t|$. This proves (6), with limits nonzero by unit normalization.

Let $U_j(a)$ be the real part of the corresponding complex total field. For the complex outgoing correction $w$ with far field $F_z$, write
$$
      \Re w=H+w_{\rm out},\qquad
      H(x)=\frac{\int e^{ix\cdot\omega}\overline{F_z(-\omega)}\,dS(\omega)}
                   {2(2\pi)^{(n-1)/2}e^{i\pi(n-1)/4}} .
$$
Indeed $2H$ has the incoming coefficient of $\bar w$, so $w_{\rm out}=(w+\bar w-2H)/2$ is outgoing with far-field norm at most $\|F_z\|_2$. See the [incoming subtraction calculation](a-spectral-test-on-the-two-measured-patterns.md#2-selecting-one-real-field-by-interior-orthogonality). This is (4), with the required smallness under either (2) or (3).

Apply the lemma to select a single unit coefficient vector for each $j$. Suppress that choice, using $P_j,U_j,b_j$ for the resulting incident, real total field and local norm. For any fixed $s>0$ we have
$$
  \sup_{\operatorname{dist}(x,K)\ge s}
                (1+|x|)^{(n-1)/2}|w_{{\rm out},j}(x)|\to0.          \tag{7}
$$
Indeed we have smooth convergence on the fixed compact part, and on the far part the representation on a fixed large sphere gives the displayed decay with a constant tending to zero. Only the outgoing term occurs in (7). Under (2) the remaining $H_j$ is uniformly $o(b_j^*)$ by Cauchy–Schwarz. Under (3) it is $o(1)/(1+|x|)$.

Let $G_j$ be the unbounded common exterior of the true and competing solids. We claim that on every unit cube $Q_y$ centered at $y$ with sides parallel to the axes,
$$
 \sup_y |Q_y\cap\{\operatorname{dist}(x,K)\ge s\}\setminus G_j|
                                      \longrightarrow0 .            \tag{8}
$$
To see this, fix $x$ in the set being measured. Choose a unit direction perpendicular to both incident directions with sign chosen to have nonnegative dot product with the vector from the nearest point of $\overline K$ to $x$. Such a direction exists because $n\ge3$. The ray from $x$ in this direction stays at distance at least $s$ by convexity, and $P_j$ is constant on it. If the ray misses the closed competitor altogether then $x\in G_j$. Otherwise at the last contact $x'$ the real total field $U_j$ vanishes by equality in $G_j$ and continuity. The point $x'$ can be very far from $y$.

Translation along the ray also preserves the entire local norm, so $b_j(x')=b_j(x)$. By (6), (7) and $n\ge3$, the outgoing contribution at $x'$ is $o(b_j(x'))$. The same holds for $H_j$ by the bounds following (7). Translating from $x$ to $y$ costs a bounded factor by (6) applied to the translated field. Consequently
$$
                   |P_j(x)|=|P_j(x')|=o(b_j(y))
$$
uniformly for such cubes and points. If (8) failed, translate a sequence of those cubes to the origin. By (6) the normalized functions converge on the fixed cube along a subsequence to a nonzero analytic function. Its zero set has measure zero, contradicting a positive lower bound on the volumes where the normalized values tend uniformly to zero. This proves (8).

For distinct obstacles there is a nonempty connected component $\Omega_j$ of one of the two exteriors minus $\overline{G_j}$. The component is bounded, lies outside $G_j$ and has at least five Dirichlet eigenvalues at most one. In fact the two total fields of the corresponding obstacle have four independent real parts and imaginary parts upon restriction, even at opposition. They vanish on the boundary of the component and belong to $H^1_0(\Omega_j)$ by truncation. See [the real independence proof](two-prescribed-eigenspaces.md), Experiment 1. The lowest Dirichlet eigenvalue is simple on a connected open set, giving a fifth eigenfunction below the four at one.

Choose five real orthonormal such eigenfunctions, extended by zero to $\mathbb R^n$. For every unit vector $f$ in their span, $\int|\nabla f|^2\le1$. On a unit cube $Q$ and measurable $E\subset Q$, Hölder's inequality and the Sobolev inequality give
$$
             \int_E |f|^2\le C_n |E|^{2/n}\int_Q(|f|^2+|\nabla f|^2).
$$
Sum over a tiling by unit cubes with $E=Q\cap\Omega_j\cap\{\operatorname{dist}(x,K)\ge s\}$. By (8) the total mass there tends to zero. Thus for all five functions we have subsequential strong $L^2$ convergence on all of space by local compactness, and weak $H^1$ convergence. Taking $s\downarrow0$ shows their limits are supported in $\overline K$, hence restrict to $H^1_0(K)$. They are orthonormal. Every combination has Rayleigh quotient at most one by lower semicontinuity applied to the same coefficients before passage to the limit. This contradicts $\lambda_5(K)\ge\lambda_{r+1}(K)>1$ and proves Theorem 1.

## 3. One small complex combination with no angle restriction

**Theorem 2.** Suppose $\lambda_2(K)>1$. For some $\epsilon(K,n)>0$ the hypothesis
$$
 \min_{|A|^2+|B|^2=1}
 \left\| A\,\frac{F_1+F_2}{2}
              +B\,\frac{F_2-F_1}{i|d_2-d_1|}\right\|_2<\epsilon(K,n)
$$
implies uniqueness from the two patterns. The threshold is uniform in all distinct directions, including opposite ones. More precisely, given any $s>0$ a sufficiently small minimum forces every competitor into the $s$ neighborhood of $\overline K$. This last assertion also holds in dimension two.

**Proof.** Along a hypothetical failing sequence take a minimizing complex combination. Its incident is
$$
    e^{ic\cdot x}\left(A\cos(\tau e\cdot x)+B\sin(\tau e\cdot x)/\tau\right),
    \qquad c=(d_1+d_2)/2,\quad 2\tau e=d_2-d_1,\quad |e|=1 .
$$
Here the actual directions are used, without changing signs. The complex incidents are bounded on every fixed ball also as the directions merge. Apply the lemma with $r=1$ separately to the real and imaginary total fields using the incoming subtraction in Section 2. The only selectable coefficient is a sign, which does not affect convergence to zero. It follows that the full complex outgoing correction tends smoothly to zero on compact subsets outside $\overline K$.

In detail, we need to exclude distant contacts even when the amplitude in parentheses is small. Denote the parenthesis as a function of $t=e\cdot x$ by $h(t)$. The translation matrix in Section 2, now for $(h,h')$, gives $(|h(t)|^2+|h'(t)|^2)^{1/2}\ge1/(2+|t|)$. In $n\ge3$ the outgoing representation bounds the complex correction and its gradient by $o(1)(1+|x|)^{-(n-1)/2}$ outside the $s/2$ neighborhood. Therefore [the transverse support test](confining-competitors-from-a-small-combination.md#1-a-test-on-the-field-outside-the-enclosure), equation (2), applies with $s$ replaced if necessary by $\min(s,1)$. It confines every competitor to the required neighborhood. For $n=2$ use [the planar confinement theorem](confining-competitors-from-a-small-combination.md) directly, which needs no eigenvalue hypothesis. Taking $s$ small preserves $\lambda_2>1$ by comparison with a dilation of $K$ about an interior point. A region of disagreement in that convex neighborhood is then impossible. $\square$

**What worked.** Bounding just the positive part uses one more spectral dimension. The spherical mean controls the other sign outside the enclosure. A line perpendicular to both directions transports the local incident norm all the way to a wall exposed from infinity. Small volume on each cube, without a global diameter bound, is enough to retain the five eigenfunctions in the limit.

**What remains.** Neither proof supplies a numerical smallness threshold or excludes a pair of obstacles whose measured patterns stay large in the indicated directions. The eigenvalue conditions and the one-sided convex enclosure are hypotheses.

[Checks](check_two_signs.py) exercise the two-sign projection identity, the local normalization at distant contact, the necessity of treating nearly coincident phases carefully and the ball eigenvalue comparison. The compactness and topological arguments are analytic.
