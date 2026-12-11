# Bounded companions force a uniform Bloch bound on the opposite lifted logarithm

Let \(f(w)=a_1 w+a_0+\sum_{j=1}^p b_j w^{-j}\), \(a_1 b_p\ne0,\ p\ge2\), be a regular univalent planar exterior chart. Fix one positive frequency and one traveling plane. Write \(U\) for its native total on the cover of the lifted coordinates \(X=f(w),\ Y=f^\#(v)\). Let \(P(X,Y)\ne0\) denote its measured Bessel jump under a positive turn in either \(w\) or \(v\).

**Theorem.** For every fixed \(B>1\) there is \(C_B<\infty\) such that on every holomorphic disk of continued zeros with \(B^{-1}\le |w|\le B\),
\[
             (1-|t|^2)\left|v'(t)/v(t)\right|\le C_B .
 \tag{1}
\]
The assertion is uniform over all disks, all sheet choices, and all parts of the analytic zero locus. One may exchange the coordinates. It follows from the impossibility of arbitrarily large univalent logarithmic disks in \(v\) with bounded \(w\), without any restriction on the initial logarithmic winding. A separate estimate needed below is that **every** fixed-coordinate slice of the measured regular jump has positive upper and lower exponential type of order \(1/2\).

## 1. A negative Laurent part of the native trace

Fix any physical center \(a\in\mathbb C\). Translate \(X=a+x,\ Y=\bar a+y\) and use source coordinates \(u\) relative to \(a\). Write \(\kappa=k^2/4\) and let
\[
 J(x,y;u)=\sum_{l\ge0}
      \frac{[-\kappa(x-u)(y-\bar u)]^l}{(l!)^2}.
\]
The compact-boundary Hankel representation gives a finite complex measure \(\mu\) on the translated wall with
\[
       P(a+x,\bar a+y)=2\pi i\int J(x,y;u)\,d\mu(u).
\]
The normalization of \(\mu\) absorbs the coefficient of the logarithm in the scattered layer. On sufficiently large exterior determinations the only terms not entire in \(x\), at fixed \(y\) on the outer chart, are
\[
                  F(x,y)=\int J(x,y;u)\log(x-u)\,d\mu(u).
\]
This follows from the [Hankel logarithm expansion](https://dlmf.nist.gov/10.8.E2). The incident term and the terms involving \(\log(y-\bar u)\) are entire in \(x\).

Continue \(y\) on the parameter cover to any one inverse over the finite point \(y=0\). Then the difference \(U-F\), initially defined for large \(x\) with its outer inverse, remains entire in \(x\). Indeed \((\partial_x\partial_y+\kappa)F=\int J_y/(x-u)\,d\mu\) is entire in \(x,y\), since \(J_y\) contains \(x-u\). Use the inhomogeneous Goursat rectangle for \(U-F\) in \(x\) and the opposite lifted parameter, with the known entire initial \(x\)-edge and the continued values at one fixed large \(x_0\). The source is entire in \(x\) multiplied by the derivative of the opposite chart. Iteration on every compact \(x\)-disk and along the compact lifted access converges by the two ordered factorials. This includes an endpoint critical for the opposite inverse. Uniqueness identifies this entire continuation with the difference for all large \(x\) on its original sheet.

Put \(P(a,\bar a+y)/(2\pi i)=\sum_{n\ge0}p_n y^n\). Remove the term \(\log x\int J(x,0;u)\,d\mu\) from \(U(a+x,\bar a)\) on the chosen lift. Its negative Laurent part at large \(x\) is
\[
             \sum_{n\ge1} L_n x^{-n},\qquad
             L_n=-n!(n-1)!\,\kappa^{-n} p_n .                      \tag{2}
\]
For the calculation, the coefficient of \(x^{-n}\) in \((x-u)^l\log(1-u/x)\) equals
\[
           (-1)^{l+1}u^{n+l}\frac{l!(n-1)!}{(n+l)!}.
\]
This follows by the finite binomial sum or the beta integral. Multiplying by \((\kappa\bar u)^l/(l!)^2\) and summing gives (2) by the expansion at \(x=0\) in the \(y\)-variable. The expansions converge absolutely on every sufficiently large circle. Removing the nonnegative Laurent part subtracts another entire function of \(x\).

## 2. The negative part has a finite nonzero singularity

Set \(L(\zeta)=\sum_{n\ge1}L_n\zeta^n\). This series has positive radius. Suppose it is entire. By (2) and the preceding decompositions the trace at \(y=0\) can then change only by the explicit \(\log x\) jump along paths missing \(x=0\).

Delete \(x=0\) and all finite critical values of the translated map \(f-a\) from the \(x\)-plane. Take based small loops, with arbitrary access stems from a large ordinary point, around each deleted point \(b\ne0\). The trace at \(y=0\) is fixed by all these loops. In fact the **two-variable germ** is then fixed by each of them. At the associated \(x\)-branch point the inverse has a finite nonzero limit \(w_c\). Use a local parameter \(\alpha\) with \(x-b=\alpha^\nu\) and the local logarithm obtained along the stem. A small loop acts locally as \(\alpha\mapsto e^{2\pi i/\nu}\alpha\), with no extra logarithmic jump in the local neighborhood of \(w_c\). The difference of the two field determinations vanishes at \(\alpha=0\) for every opposite parameter near the selected one, because the inverse germs coalesce. It vanishes identically on the opposite edge \(y=0\), in the sense of the chosen fixed lift, by the trace argument and reversal of the stem. Both determinations solve the same pulled-back mixed equation in \(\alpha\) and the opposite local parameter. The zero edge data make the difference zero by Goursat uniqueness. Reversing the stem gives equality of the full germs. If the inverse was unramified the same conclusion is immediate.

A positive large exterior \(x\)-loop adds \(P\) to the full germ. Choose generators of the punctured plane expressing that loop as the product of based positive loops around the deleted points, placing the loop about zero last. For example take disjoint stems in the enclosing disk and order them at the base point, or conjugate generators to move the zero loop last. Every other generator just proved to fix the germ can be taken with any stem. It follows that the loop about zero adds \(P\). Its positive powers therefore add the corresponding multiples of \(P\), since this is an entire function of the physical coordinates. Yet some positive power returns the full germ to itself. Indeed the local inverse over \(x=0\) has finite ramification with every root finite and nonzero, so a full local cycle and its access reversed return both the root and its logarithm. This contradicts \(P\not\equiv0\). Thus the convergence radius \(R\) of \(L\) is finite.

## 3. A lower bound at every large radius for the measured period

All singularities of \(L\) on \(|\zeta|=R\) come from finitely many inverse critical values. Each is a convergent Puiseux germ with finite value, by the lifted continuation in two logarithms, the local inverse at a finite nonzero \(x\), and the subtractions in §1. Let \(\delta>0\) be the smallest nonintegral exponent occurring on this circle. Then for some distinct points \(\zeta_1,\ldots,\zeta_m\) on the circle and nonzero constants \(A_j\),
\[
       L_n=R^{-n} n^{-1-\delta}
          \left[\sum_{j=1}^m A_j(R/\zeta_j)^n+o(1)\right].
\]
Indeed subtract at each singularity the finitely many fractional terms up to an order larger than an integer \(h>1+\delta\), using powers of \(1-\zeta/\zeta_j\) holomorphic in the disk. The residual boundary function is \(C^h\), so its coefficients are \(O(R^{-n} n^{-h})\) by integration by parts. The subtracted terms have the stated leading asymptotics from the binomial coefficients and the gamma ratio. The finite Vandermonde matrix on the distinct phases is invertible, so for every large \(n\) some \(l\in[n,n+m-1]\) satisfies \(|L_l|\ge cR^{-l} l^{-1-\delta}\). Indeed the vector of the \(m\) consecutive phase sums is that fixed matrix times a vector with constant nonzero Euclidean norm.

Using (2) and Cauchy's coefficient bound with \(n=\lfloor\sqrt{\kappa r/R}\rfloor\), Stirling's formula gives
\[
        c_1\sqrt r\le
        \sup_{|y|=r}\log^+|P(a,\bar a+y)|
                  \le C_1\sqrt r                              \tag{3}
\]
for all sufficiently large \(r\). The lower bound also holds for the unshifted physical second argument on \(|Y|=r\), by nesting disks and the maximum principle. The upper bound follows directly from the regular kernel. The same proof with the coordinates exchanged applies to every fixed \(Y\).

## 4. Large logarithmic disks with bounded opposite coordinate

If (1) failed, the image of \(\log v\) on some disks would contain univalent disks of radii tending to infinity. Here is the elementary rescaling. Move a point with large hyperbolic derivative to zero by a disk automorphism. For the resulting function \(H=\log v\), maximize \((1/2-|z|)|H'(z)|\) on \(|z|\le1/2\), at \(z_0\), and put \(d=1/2-|z_0|\). On the disk of radius \(d/2\), \(|H'|\le2|H'(z_0)|\). Cauchy's estimate gives \(|H'(z)-H'(z_0)|\le |H'(z_0)|/2\) on \(|z-z_0|<d/32\). Thus \(H\) is univalent there and its image contains the disk of radius \(d |H'(z_0)|/64\) about its central value by comparison with the linear term. These radii are unbounded.

Taking a subdisk of one fourth the radius in the direction of increasing absolute real part, and a subsequence, gives growing log disks centered at \(\log r_j+i\theta_j\) with \(r_j\to0\) or \(r_j\to\infty\). Subtract integer multiples of \(2\pi i\) to leave \(\theta_j\) bounded. The inverse disks give graphs \(w=w_j(\zeta),\ v=r_j e^\zeta\) on every fixed \(\zeta\)-box for all sufficiently large \(j\). By boundedness, the lower bound on \(|w|\), Montel and Liouville, take a subsequence with \(w_j\to w_*\ne0\) uniformly on compact sets, including convergence of derivatives. Choose logarithms of \(w_j\) bounded on fixed boxes and use \(\log r_j+\zeta\) for the second log. Then
\[
                 U(w_j,v)=-m_j P(f(w_j),f^\#(v))
 \tag{4}
\]
with one integer \(m_j\) on each growing disk, using that a turn in either logarithm has the same increment. No bound on \(m_j\) was imposed.

Let \(\tau=(p+1)/2\). If \(r_j\to0\) and \(\log(1+|m_j|)=o(r_j^{-\tau})\), apply the [small companion test, §2](small-companion-annuli.md). That proof used the polynomial winding bound only to add its logarithm to the regular Bessel jump on the growth scale \(r_j^{-\tau}\). The present little-oh bound gives exactly the same estimate. If \(r_j\to\infty\) and \(\log(1+|m_j|)=o(r_j)\), choose a growing incident ray in \(Y=f^\#(v)\) within one fixed box. The native correction on bounded \(w\) and bounded arguments has log modulus \(O(\sqrt{r_j})\) by the outer-characteristic estimate, as does \(P\). The growing incident modulus contradicts (4).

It therefore suffices after passage to a subsequence to consider
\[
 \log(1+|m_j|)\ge c M_j,\qquad
      M_j=
       \begin{cases}
        r_j^{-\tau}, &r_j\to0,\\
        r_j, &r_j\to\infty .
       \end{cases}
\]
Put \(R_j=r_j^{-p}\) in the first case and \(R_j=r_j\) in the second. For each fixed \(L>0\) the variable \(Y\) can be taken on the full polar rectangle
\[
           e^{-L} d_0 R_j\le |Y|\le d_0 R_j,\qquad
                   -1\le\arg Y\le 2\pi+1
\]
with a fixed small \(d_0>0\). Indeed the outer or the inner Puiseux inverse is in a fixed box of \(\zeta\), depending on \(L,d_0\), and the companion \(X_j(Y)=f(w_j(\zeta(Y)))\) converges to \(a=f(w_*)\) there. Its variation on the radial segments tends to zero by Cauchy's estimate in the slightly larger log rectangle.

On this rectangle the upper estimate for the native \(U\) in (4) is
\[
 \log^+|U|\le
      \begin{cases}
           C d_0^{\tau/p} M_j+o_{L,d_0}(M_j),&r_j\to0,\\
           C d_0 M_j+o_{L,d_0}(M_j),&r_j\to\infty .
      \end{cases}
\]
The constants in front are independent of \(L,d_0\), since \(w_j\) lies in a fixed compact log disk and the argument of \(v\) can stay in a fixed interval. These are the [fixed-edge upper estimate](analytic-end-exclusion.md) and the exterior incident and layer bounds. Thus for sufficiently small fixed \(d_0\), (4) gives \(|P(X_j(Y),Y)|\le e^{-c M_j/2}\) on this rectangle for all sufficiently large \(j\).

## 5. An almost constant graph of exponentially small period is impossible

Fix a ray in the rectangle and follow it from radius \(e^{-L} d_0 R_j\) to radius \(d_0 R_j\). Write \(Y(t)\) for this path and \(\alpha(t)=X_j(Y(t))\). The compact-source kernel gives
\[
 \log^+|P(X,Y(0))|\le C\sqrt{e^{-L}d_0 R_j}
\]
for \(X\) in a fixed compact disk about \(a\), with a constant independent of \(L,d_0\). For each \(Z\) on the path of \(\alpha\) or in the segment back to \(a\), use
\[
 \begin{split}
 P(Z,Y(t))={}&P(Z,Y(0))-P(\alpha(t),Y(0))+P(\alpha(t),Y(t))\\
 &-\kappa\int_{\alpha(t)}^Z\int_0^t
                P(x,Y(s))Y'(s)\,ds\,dx .
 \end{split}
\]
The third term is bounded by one. The path variation of \(\alpha\) and its distance to \(a\) are \(o_{L,d_0}(1)\), and the \(Y\)-length is at most \(d_0 R_j\). The two ordered triangles followed by one rectangle, as in [the zero-graph formula, §4](analytic-end-exclusion.md), cost \(o_{L,d_0}(\sqrt{R_j})\) in log modulus. This argument uses only bounded forcing on the moving edge, not an exact zero. We obtain
\[
 \sup_{|Y|=d_0 R_j}\log^+ |P(a,Y)|
      \le C e^{-L/2}\sqrt{d_0 R_j}+o_{L,d_0}(\sqrt{R_j}).
\]
Choose \(L\) large, then \(j\) large, to contradict (3). This proves (1).

**Consequence.** Along any unit-disk parametrization with bounded nonzero companion as in (1), both the modulus of \(v\) and its reciprocal have at most polynomial growth toward the boundary, by integration of the derivative. In particular the graph exclusion for a bounded lifted companion has no sheet-number assumption. The bound is uniform on all holomorphic disks, including those in an arbitrary maximal continuation of a matching rival wall that remain in this region.

**Limit.** A holomorphic Bloch function can be unbounded and have logarithmic divergence along an approach to the disk boundary. This result rules out unbounded derivative in the hyperbolic metric while the opposite lift stays in a fixed compact annulus. It does not preclude a slowly escaping path or an escape in which neither companion stays bounded.

