# Two directions chosen in advance and one angular order of the second pattern

Let $n\ge3$, $k>0$ and let $d_1,d_2$ be any two prescribed **nonparallel** unit directions. Choose a two-dimensional plane $P$ perpendicular to $d_1$ on which $d_2$ has nonzero projection. Fix a center $c$ and let $Q_\alpha$ be rotation through angle $\alpha$ in $P$, acting as the identity on $P^\perp$. The rotation axis in physical space is $c+P^\perp$. In three dimensions it is the line $c+\mathbb R d_1$.

For a sound-soft obstacle $D$ define the centered pattern and its angular projections by

$$
 F_D(\hat x,d)=e^{ik(\hat x-d)\cdot c}u_D^\infty(\hat x,d),
 \qquad
 F_{D,m}(\hat x,d)=\frac1{2\pi}\int_0^{2\pi}
                 F_D(Q_\alpha\hat x,d)e^{-im\alpha}\,d\alpha .
 \tag{1}
$$

These are the pattern of $D-c$ and its angular Fourier coefficients, written as functions of $\hat x$ so no choice of zero angle is needed. One angular order means a **function** of the remaining observation coordinates, not a single receiver value.

**Theorem.** Consider any two bounded nonempty $C^2$ sound-soft obstacles with connected exteriors, possibly disconnected. Suppose that for each obstacle only finitely many orders in (1) at $d_1$ are nonzero. We do not need the coefficients, their number or even equality of the two first patterns. Then both obstacles are invariant under all the rotations about $c+P^\perp$. In particular the only possible nonzero order at $d_1$ is zero.

If the obstacles are different, then

$$
       F_{D,m}(\cdot,d_2)\ne F_{D',m}(\cdot,d_2)
       \quad\text{for every integer }m\text{ with }|m|\ge kR ,
 \tag{2}
$$

where $R$ is any common upper bound on the distances of their points to $c+P^\perp$.

Thus when the first measured pattern has finite angular support, **the two prescribed plane waves identify the obstacle against arbitrary competitors**. No assumption of symmetry on the competitors is needed. Under this data condition the following smaller measurements suffice.

* With a common cylindrical radius bound $R$, equality at any one prescribed second-wave order $|m|\ge kR$ suffices.
* With no such bound, use any predetermined infinite set of distinct orders of the second pattern, for example $m=2^j$, $j=0,1,\ldots$. Equality on these orders is impossible for different obstacles.
* With the full first pattern one can also bound all its competitors from that measurement alone, and then test just one order of the second pattern. This last choice of which data to read can depend on the first pattern. The incident fields themselves are fixed throughout.

## 1. Why finite angular support forces symmetry

Translate by $-c$. Rotation covariance gives
$F_{Q_\alpha D}(\hat x,d_1)=F_D(Q_{-\alpha}\hat x,d_1)$ in the translated coordinates. These functions belong to one finite-dimensional span by (1). By the [one-wave countability theorem](one-wave-in-any-finite-dimensional-space.md), there are at most countably many rotated obstacles. The orbit is connected in Hausdorff distance and hence a point, proving invariance. Covariance then gives vanishing of every nonzero order.

Here is also a direct proof in this special case, independent of that theorem. Write $x=y+\rho e_\phi$, $y\in P^\perp$, $\rho>0$, where $e_\phi$ is the unit vector of angle $\phi$ in $P$. Denote the first scattered wave by $w$. Outside a ball the angular expansion is finite,

$$
                 w(x)=\sum_{j\in J} a_j(y,\rho)e^{ij\phi},
 \tag{3}
$$

where $J$ consists of the orders with nonzero far-field projections. Indeed angular projection commutes with Helmholtz and the radiation condition outside the ball, so Rellich uniqueness kills every other order. $J$ is nonempty since a plane wave alone cannot satisfy the boundary condition.

The differential equation $\prod_{j\in J}(\partial_\phi-ij)w=0$ continues to the connected physical exterior. Off the axis the individual coefficients in (3) are therefore locally independent of $\phi$ and given at each fluid point by

$$
            a_j=e^{-ij\phi}\prod_{\ell\in J,\ \ell\ne j}
                 \frac{\partial_\phi-i\ell}{ij-i\ell} w .
$$

These functions are real analytic there. The exterior with the axis removed is connected, since a path through an open set can be perturbed to avoid an affine subspace of codimension two.

Suppose the rotation vector is transverse to the boundary somewhere. In a small box the wall has angle $\phi=\psi(y,\rho)$ and the adjacent fluid lies on one angular side. Evaluating the coefficients at a fixed nearby angle on that side gives (3) up to this wall by continuity. Since the incident factor $p=e^{ikd_1\cdot y}$ is independent of $\phi$, the two Laurent polynomials

$$
 p+\sum_{j\in J}a_j Z^j,\qquad
 \bar p+\sum_{j\in J}\bar a_j Z^{-j}
 \tag{4}
$$

have the common root $Z=e^{i\psi}$ for an open set of $(y,\rho)$, hence throughout an open fluid box. If $J\subset\{0\}$ this already makes the total field zero in that box, which is impossible. Otherwise clear each Laurent polynomial by its lowest exponent, including the incident exponent zero. The resultant of the resulting two polynomials vanishes throughout the connected fluid off the axis by real analyticity. We use only the elementary resultant criterion, which follows by taking the determinant of the map $(A,B)\mapsto A f+B g$ for polynomials $f,g$ of degrees $a,b$ with $\deg A<b$, $\deg B<a$. A common root makes the map singular, and with exact degrees coprime polynomials give an injective map by divisibility.

Choose a ray $x=r\theta$ off the axis on which all the nonzero angular far-field projections are nonzero simultaneously. This is possible by real analyticity and finiteness. Divide the first polynomial in (4) by $p$ and the second by $\bar p$. On the ray the coefficients of the first scattered part are

$$
       b_j(r)=a_j/p=r^{-\sigma}e^{i\lambda r}(B_j+O(r^{-1})),
       \quad \sigma=(n-1)/2,\quad \lambda=k(1-d_1\cdot\theta)>0,
       \quad B_j\ne0 .
 \tag{5}
$$

Indeed the angular coordinate of the ray is fixed, so the factor $e^{-ij\phi}$ is absorbed into $B_j$. The second scattered part has coefficients $\bar b_j(r)$ at the opposite exponents. For all sufficiently large $r$ both polynomials have their exact degrees after clearing powers, and both constant coefficients are nonzero. Thus the resultant gives a common root $Z\ne0$ for every such $r$. The root set is invariant under $Z\mapsto1/\bar Z$ by (4), so choose $|Z|\ge1$. Necessarily $|Z|\to\infty$ since on each compact annulus both normalized Laurent polynomials tend uniformly to one.

Both $M=\max J$ and $N=-\min J$ must be positive, or one polynomial tends to one even at these roots. In the first scattered sum the term of degree $M$ dominates all others, since the coefficient ratios are bounded by (5). The same holds for degree $N$ in the second. Hence

$$
                 b_M(r)Z^M=-1+o(1),\qquad
                 \bar b_{-N}(r)Z^N=-1+o(1).
$$

Taking absolute values forces $M=N$ by comparing $\log|Z|/\log r$. Taking the ratio would then force $e^{2i\lambda r}B_M/\bar B_{-M}\to1$ for all large $r$, impossible since $\lambda>0$. This excludes every transverse point. The rotation field is tangent everywhere, including on the axis where it is zero. Its flow preserves the wall and the solid. This finishes the direct proof.

## 2. A centrifugal bound in the region of disagreement

Remain in centered coordinates. For an invariant obstacle, angularly project the second total field $U_D$ in space:

$$
 U_{D,m}(x)=\frac{1}{2\pi}\int_0^{2\pi}U_D(Q_\alpha x,d_2)
                                    e^{-im\alpha}\,d\alpha .
 \tag{6}
$$

It has zero Dirichlet values and its outgoing part has pattern (1). The projected incident field is nonzero for every $m$. Indeed write the projection of $d_2$ in $P$ as $h e_\beta$ with $h>0$. In the expansion of $\exp(ikh\rho\cos(\phi+\alpha-\beta))$ the coefficient at $m$ starts at order $|m|$ with
$(ikh\rho/2)^{|m|}e^{im(\phi-\beta)}/|m|!$. The remaining incident factor is $e^{ikd_2\cdot y}$. In particular (6) is not identically zero, since otherwise this nonzero entire incident field would be outgoing and hence zero by Green's identity and Rellich uniqueness.

Suppose the projected patterns at $m$ agree. Let $H$ be the unbounded common exterior component. Then $U_{D,m}=U_{D',m}$ on $H$ by Rellich uniqueness and continuation. For different obstacles, after switching names if needed, the exterior $E_D$ contains a connected component $C$ of $E_D\setminus\overline H$ which is nonempty, by taking an open material difference. It is bounded. Its points have $\rho\le R$ because all points with $\rho>R$ have an outward radial path to infinity avoiding both obstacles.

The restriction $v=U_{D,m}|_C$ is nonzero by unique continuation in $E_D$ and vanishes on $\partial C$. On $\partial D$ this is the boundary condition. A remaining boundary point belongs to $\partial H$ within $E_D$ and hence to $\partial D'$, since a joint-fluid ball meeting $H$ belongs to $H$. There the equality from $H$ gives zero values. Thus $v\in H^1_0(C)$ even if $\partial C$ is irregular. Indeed it has finite energy and one can truncate each real component $f$ to $(f-\epsilon)_+-(-f-\epsilon)_+$, supported compactly in $C$, then take the $H^1$ limit.

Equation (6) gives $\partial_\phi v=imv$ off the axis. Testing the Helmholtz equation against $v$ now gives, for $m\ne0$,

$$
 k^2\int_C |v|^2=\int_C|\nabla v|^2
 \ \ge\ \int_C\frac{m^2}{\rho^2}|v|^2
 \ >\ \frac{m^2}{R^2}\int_C |v|^2 .
 \tag{7}
$$

The last inequality is strict because $\rho<R$ almost everywhere and $v$ is nonzero. This contradicts $|m|\ge kR$ and proves (2).

There is a sharper version including $m=0$. In (2) one may replace $|m|\ge kR$ by

$$
 J_{|m|}(t)>0\qquad(0<t<kR),
 \tag{8}
$$

so equality of $kR$ with the first positive zero is allowed. Here $J_l(t)=\sum_{a\ge0}(-1)^a(t/2)^{l+2a}/(a!(l+a)!)$. To see this, set $f(\rho)=J_{|m|}(k\rho)$. Its series gives $(\rho f')'=(m^2/\rho-k^2\rho)f$. For a smooth test function $w$ of compact support in $0<\rho<R$, integration by parts gives

$$
 \int_0^R\left(|w'|^2+(m^2/\rho^2-k^2)|w|^2\right)\rho\,d\rho
       =\int_0^R f^2|(w/f)'|^2\rho\,d\rho\ge0.
$$

Apply this along radial lines to the zero extension of $v$. For the approximation, $C$ is rotation invariant because it is a component of an invariant open set and the rotation group is connected. Approximate $v$ by smooth compactly supported functions in $C$ and project them to order $m$ by (6). To remove the axis for each fixed smooth function, multiply by a cutoff which is zero up to $\epsilon^2$, one from $\epsilon$ onwards and linear in $\log\rho$ between. The squared gradient cost on bounded sets is $O(1/|\log\epsilon|)$ and the piecewise smooth cutoff may be smoothed. Integrating in $\phi,y$ and passing to the $H^1$ limit gives $\int_C|\nabla_P v|^2\ge k^2\int_C|v|^2$. The equation leaves no energy for derivatives along $P^\perp$. The zero extension would thus be constant along at least one direction and have bounded support, impossible for nonzero $v$.

## 3. A radius from the first measurement

The full first pattern determines the outgoing solution outside a sufficiently large ball by its outgoing spherical expansion. Take a radius $R$ outside which that expansion defines a solution of modulus strictly less than one, including on the sphere. Such a radius exists by convergence beyond an enclosing sphere of the true obstacle and decay. If a candidate reached radius $r\ge R$, choose a boundary point of greatest radius. The candidate scattered wave agrees with the expansion outside the sphere of that greatest radius and by continuity at the point itself. Its modulus there must be one to cancel the plane wave. Thus every candidate lies in the ball of radius $R$, which also bounds distance to the axis.

**What worked.** The first measurement forces a common continuous symmetry. Projecting the second measurement then produces a nonzero total field in any desired angular order. High angular variation alone requires more Dirichlet energy than the fixed frequency permits in the bounded region of disagreement.

**Where this stops.** The finite angular support test is exact. Small nonzero coefficients do not pass it. A general obstacle need not pass, and the second direction must move under the rotations, excluding opposite directions. The earlier [rotational result](../scratchpad/soft-rotational-obstacles-all-rivals.md) starts with a rotationally invariant obstacle and uses a full nonaxial pattern. Here the first data certify the symmetry of every candidate, permitting the reduced second measurement.
