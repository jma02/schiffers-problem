# Complex observation growth and finitely many exact observations

Fix any prescribed real plane wave at any $k>0$. In the plane, two distinct strictly convex, real-analytic sound-soft obstacles can have the same first-order complex growth radii at **every** center and the same values of any prescribed finite list of complex observation derivatives. Their full far fields differ. This tests the proposed inference using physical Dirichlet data, even when the true walls equal their own convex hulls.

## What the growth radius measures

Write $z=e^{i\theta}$, $\omega(z)=((z+z^{-1})/2,(z-z^{-1})/(2i))$, and let $F$ be the physical far field. On this complex characteristic curve the Green representation extends $F$ holomorphically to $\mathbb C^*$. Write $a_n(c)$ for the Laurent coefficients of $e^{ikc\cdot\omega(z)}F(z)$. Then

\[
 R_F(c)=\frac2k\limsup_{n\to\infty}
 \big((n-1)!\max(|a_n(c)|,|a_{-n}(c)|)\big)^{1/n}
\]

is the smallest excluded radius for single-valued outgoing continuation about $c$. The centered Fourier–Hankel expansion proves this by the fixed-argument large-order Hankel asymptotic. Equivalently $kR_F(c)/2$ is the larger of the first-order maximum-modulus types at the two Laurent ends. For a physical disk centered at zero of radius $a$, $R_F(c)=|c|$ for every $a$, while the centered scale $\rho^{-1/2}\log\max_{|z|=\rho}|F(z)|\to ka$ retains the radius. [Growth formulas and disk calculation](../../Schiffer_Ansh/scratchpad/complex-support.md)

Concentric disks also agree in the separate leading growth on every complex ray at both ends. Indeed a nonzero function $G$ holomorphic on an exterior annulus with $\log^+ M_G(s)=o(s)$ has $\limsup_{s\to\infty}s^{-1}\log|G(se^{i\phi})|=0$ in every direction. Rotate a putative direction of strictly negative limsup to the positive axis. On the upper half-disk with diameter $[s,3s]$, the logarithm is bounded above by $-\delta s$ on its diameter for some $\delta>0$ and by $o(s)$ on its arc. The two-constants theorem bounds it by $-c s$ on $2s e^{i\theta}$ for $1/20\le\theta\le1/10$, using the positive minimum harmonic measure of the diameter on this fixed rescaled compact arc. The circular mean at $2s$ is then at most $-c' s$. This contradicts convexity of the circular logarithmic mean in $\log s$, which gives an affine lower bound there. Apply this to the disk far field at each end using the square-root growth bound above. Multiplication by the translation exponential adds the same explicit directional indicator for each radius.

## A family with the same growth radii

Let $m$ count prescribed real readings, with each complex derivative counted twice. Put $R=2, r=1/R$, let $b>0$, and take $v=(v_1,\ldots,v_{m+1})\in S^m$. Set

\[
 h(s)=\sum_{j\ge1}4^{-j}s^{2^j},\qquad
 f_v(t)=h(t/R)+\sum_{j=1}^{m+1}v_j(t/R)^j,\qquad
 \psi_v(t)=\frac{bt}{r}
 \exp\{\epsilon[f_v(t)-f_v(r^2/t)]\}.
\]

Use the closed annulus $r\le |t|\le R$. The series for $h,h'$ converge uniformly on the closed unit disk. The series for $(s\partial_s)^2h$ diverges radially at every dyadic root of unity, since its tail there consists of positive powers of the radial variable tending individually to one. Thus no outer arc admits holomorphic continuation of $h(t/R)$. All the other terms in the exponent extend through the outer circle. Since $\psi_v$ has finite nonzero limiting values, a local logarithm shows its outer circle is also a full natural boundary.

Choose a common sufficiently small $\epsilon>0$. Uniform $C^1$ closeness to $bt/r$ gives injectivity on the closed annulus. Indeed any chord through the inner hole can be detoured along the shorter inner-circle arc with total length at most $\pi/2$ times the chord length. A derivative error below $2b/(\pi r)$ therefore suffices. On the inner circle the exponent is purely imaginary, and $\psi_v(r)=b$. This boundary maps onto $|x|=b$ with degree one. The physical wall $\psi_v(|t|=1)$ is an analytic embedded curve with positive curvature by uniform $C^2$ closeness there to the circle of radius $2b$. Its solid $K_v$ lies in $B_{3b}$.

The annular continuation theorem applies to these charts. It gives a single-valued physical Helmholtz continuation outside $|x|\le b$ and failure of continuation from its exterior across every point of $|x|=b$. Its hypotheses are univalence on the annulus, an inner analytic collar, an outer Jordan edge, and a full outer natural boundary. The proof uses the zero trace of the physical field. If the field continued through a core point, its holomorphic wall equation and Weierstrass preparation would continue the outer chart through a nearby edge arc. The inner collar exists here since the reflected term is holomorphic for $|t|>r^2/R$ near the inner circle and the inner derivative stays nonzero. [Annular construction and proof](../distinct-analytic-walls-with-the-same-physical-core.md) · [Physical nonextension proof](../physical-natural-boundary-determines-the-analytic-wall.md)

It follows that $R_{F_v}(c)=|c|+b$ for every $v,c$. A smaller excluded disk would give regular continuation through a point on the core circle farthest from $c$, agreeing with the native continuation on its outer side by connectedness of the exterior of two disks.

Different parameters give different physical walls. If two walls agree, both maps take $r<|t|<1$ onto the same region between the core and the wall. The transition map preserves the annulus ends and hence is a rotation, by uniqueness of harmonic measure $\log(|t|/r)/\log(1/r)$. Both maps send $r$ to $b$, which fixes the rotation. Equality of the maps forces equality of their exponents, since these agree at $r$. Comparing their positive Laurent coefficients yields equality of the parameter vectors.

## Identical finite tests, different full data

The map sending $v$ to the chosen $m$ real readings is continuous. The wall parametrizations depend continuously in $C^2$, so the scattered Cauchy data on a fixed enclosing circle vary continuously by exterior Dirichlet well-posedness under smooth pullback. Green representation there gives locally uniform convergence on $\mathbb C^*$, including each fixed derivative by Cauchy's formula. Borsuk–Ulam gives some $v$ for which all readings agree at $v,-v$. This also works for any $m$ functionals continuous in the locally uniform topology on the complex observation curve. [Far-field dependence on the boundary](https://epubs.siam.org/doi/10.1137/S0036139997332257)

Choose $3bk<j_{0,1}$, where $j_{0,1}$ is the first positive zero of $J_0$. The containing disk then has first Dirichlet eigenvalue above $k^2$. Full far-field equality for distinct obstacles in that disk would produce a bounded discrepancy domain with Dirichlet eigenvalue $k^2$, contradicting domain monotonicity. Thus the two holomorphic observation functions differ elsewhere. [Fixed-angle small-obstacle uniqueness](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)

At a hypothetical exact match the discrepancy conormal also annihilates every complex characteristic plane wave. Green's identity against $e^{-i\zeta\cdot x}$ holds for every $\zeta\cdot\zeta=k^2$ on a Dirichlet eigenchamber. All tangential derivatives follow by holomorphy. The physical examples show exactly what is lost by retaining only the growth radii and finitely many observations. Whether the full observation function excludes a second zero wall in the nested or crossing alternatives remains open.
