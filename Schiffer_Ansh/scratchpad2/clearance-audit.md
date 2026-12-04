# Auditing frequency-band clearance and certifying a lower bound

Fix a positive compact frequency interval \(I\), a traveling direction \(d\), and a bounded one-sided \(C^2\) planar Jordan domain \(W\). A strictly buried rival is a sound-soft smooth solid \(K\Subset W\), with connected exterior, whose full far field agrees with that of \(\bar W\) at the prescribed \((k,d)\). The direction is fixed throughout the frequency arguments. A collar width can be certified by finitely many local tests on the native field of \(W\). The tests below give the frequency and spatial sizes of the neighborhoods they certify, including at a parameter with an exterior common zero arc. They use neither a list of the exceptional frequencies nor the shapes of their buried rivals. [Frequency-band proof](chamber-frequency-clearance.md) · [Earlier analytic-host argument](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/soft-varying-wave-inner-clearance.md)

## Audit of the real branches and boundary access

One buried match at any parameter supplies analytic Helmholtz continuation across the entire fixed wall. The solid's compact containment gives a collar for this particular match. In the plane a regular \(C^1\) wall inside the zero set of a real Helmholtz solution follows one analytic branch, including at a critical point. The branches through a critical point have distinct tangent lines. Thus the fixed wall is analytic, or the whole buried class is empty. Subsequent rival walls need no common-size exterior neighborhoods. For a global closest pair, the open normal gap from the outer wall to the inner solid lies in its exterior. A small connected fluid-side chart around the contact contains part of this gap and inherits agreement by unique continuation. Shrinking the chart separately for each rival produces an entire real arc, even when other components lie nearby. [Wall activation and first contact](https://github.com/jma02/schiffers-problem/blob/9d89b8e/scratchpad/unconditional-round/128-wall-clearance.md)

The fixed analytic wall gives a different uniformity. Its two native quadratures have extensions to a fixed *complex* spatial chart as the wave parameters vary in a small compact neighborhood. Divide by an analytic wall defining function \(\rho\) with nonzero differential to obtain \(a,b\). Fix a common regular spatial Weierstrass direction \(w\), with complementary coordinate \(z\). The roots on a sufficiently small fixed \((z,w)\) bidisc are captured by two monic polynomials. On a sequence with zero arcs in the bidisc their common monic factors have bounded coefficients because every root stays in a fixed \(w\) circle. The quotients have the same bounds, so the monic normal limit is a genuine divisor of both limiting polynomials. At the wall center the limited factor has pure-power restriction in the \(w\) coordinate. Its spatial leading term divides that of \(a\). The latter consists of distinct real lines transverse to the wall, because the original real Helmholtz leading term is harmonic and the wall factor has been removed. A nonconstant real divisor therefore has simple angular roots. Its regular real exterior half-branches persist by \(C^1\) convergence on a ball strictly outside the wall. This rules out loss of reality of the common branch in this argument.

For comparison, the real zero circles of the monic polynomials \(w^2+z^2-\epsilon\), \(\epsilon>0\), shrink to an isolated point. The square-free *real linear* leading factor property is essential to the plane proof. The independent higher-dimensional proof replaces the real lines by opposite signs on an exterior hemisphere. If a homogeneous factor of a real harmonic leading term were globally semidefinite, orthogonality of the harmonic to lower degree polynomials would contradict integrating the factor times the square of its complementary factor. Odd parity of a factor of fixed sign on the outward hemisphere forces a tangent hyperplane factor, and after dividing it off the same semidefinite argument applies. The removed wall's linear factor cannot occur twice in the harmonic polynomial. These facts justify the opposite-sign step for the residual common divisor. A separating real zero set contains a codimension-one analytic stratum even when its chosen defining function vanishes to higher order there.

## Quantitative local test in the plane

Fix \((\kappa,p)\in I\times\partial W\), and write \(t\) for the *inward signed distance*. Here \(a=u/t,\ b=v/t\), with \(u,v\) the two physical real phases. The signed distance is analytic on a sufficiently narrow tube. If either quotient is nonzero at \((\kappa,p)\), a lower bound on its modulus in a product neighborhood proves the required local exclusion. Suppose both vanish.

Use a fixed spatial Weierstrass bidisc centered at \(p\), with coordinates \((z,w)\), so that the two prepared monic factors \(A(k,z,w), B(k,z,w)\) have at the center the pure powers \(A(\kappa,0,w)=w^{m_a}\), \(B(\kappa,0,w)=w^{m_b}\). Here \(A,B\) include all roots in the chosen \(w\) circle. Their coefficients extend holomorphically in \((k,z)\) on a smaller polydisc. Indeed the exterior forward solution is holomorphic in complex \(k\) near \(\kappa\). The harmonic lift \(e^{ks}U(k,x)\) and the fixed analytic Dirichlet wall give uniform spatial factorial estimates on a compact complex-frequency disc. Its spatial Taylor coefficients depend holomorphically on \(k\), by their identification with the exterior derivatives. For real phases take sums and differences with the Schwarz conjugate extension. One can then use contour integrals of the logarithmic derivatives in \(w\) to prepare \(A,B\). Let
\[
           D(k,z)=\operatorname{Res}_w(A(k,z,\cdot),B(k,z,\cdot)).
\]
A physical wall arc anywhere in the open bidisc at real \(k\) implies \(D(k,\cdot)\equiv0\). Its projection is infinite because \(A\) has finite fibers. This observation permits a test on a single transverse fiber separate from the proposed arc.

**A nonzero frequency coefficient exists.** If \(D\) vanished identically in both variables, at every real \(k_j\to\kappa\) there would be a nonconstant monic common divisor on the base disc. Choose the \(k_j\) outside the exterior-arc frequencies, which are locally finite for this fixed direction. Common divisors and their quotients are bounded and holomorphic in \(z\) after removing poles, by the root bounds. Take a subsequence of constant positive degree and normal limits. At \(\kappa\) the limiting divisor passes through \(p\), by the pure-power restriction. The real exterior branch argument above would now produce exterior arcs at these very \(k_j\), a contradiction. An actual inner-wall arc at the \(k_j\) is unnecessary in this step, since the hypothetical identity of resultants supplies each common divisor already. Consequently one can select a *real* base value \(z_0\) for which \(D(k,z_0)\) is not identically zero as a function of \(k\). [Fixed-direction exterior-arc frequencies](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/fixed-obstacle-discrete-wall-frequencies.md)

Suppose \(M>0\) bounds \(|D(k,z_0)|\) on a closed complex frequency disc \(|k-\kappa|\le R\) inside the preparation neighborhood. Let \(\ell\) be the first nonzero Taylor coefficient's index and let \(c=|\partial_k^\ell D(\kappa,z_0)|/\ell!>0\). Then throughout
\[
  0<|k-\kappa|<\eta,\qquad
  \eta=\min\!\left(\frac R2,\frac{cR^{\ell+1}}{4M}\right),             \tag{1}
\]
the bidisc contains no common real zero arc at that frequency. Indeed the error in \(D(k,z_0)/(k-\kappa)^\ell\) is bounded by \(M|k-\kappa|/[R^{\ell+1}(1-|k-\kappa|/R)]\), at most \(c/2\). For \(\ell=0\) the same arc exclusion includes \(\kappa\) itself. Formula (1) uses only the native fixed-host forward map near \(\kappa\), which can be computed for the known reference without obtaining extra physical columns.

**The central frequency has an independent spatial estimate.** At \(\kappa\), let \(P_m\) be the first nonzero homogeneous Taylor polynomial of the real quotient \(a(p+\xi)\), using orthonormal Euclidean axes, and let \(e\) be a unit tangent to \(\partial W\) at \(p\). If \(m\ge1\), its leading lines are simple and transverse to \(e\). Therefore
\[
         c_p=\min_{\omega\in S^1}
              (|P_m(\omega)|+|\partial_eP_m(\omega)|)>0.               \tag{2}
\]
Take a smooth unit vector field \(T\) tangent to the parallel curves \(t=\text{constant}\), with \(T(p)=e\). On \(0<r<r_0\) choose \(M_p>0\) bounding the sum of the two scaled Taylor errors divided by \(r\), that is
\[
  \left|r^{-m}a(p+r\omega)-P_m(\omega)\right|
 +\left|r^{1-m}Ta(p+r\omega)-\partial_eP_m(\omega)\right|
      \le M_p r
\]
uniformly on the circle. Taylor's formula bounds \(M_p\) by derivatives of \(a\) through order \(m+1\), a Lipschitz bound for \(T\), and the known coefficients of \(P_m\) on a closed subchart. Hence no simultaneous zero of \(a,Ta\) occurs at
\[
                0<|x-p|<\min(r_0,c_p/(2M_p)).                        \tag{3}
\]
For \(m=0\) continuity of \(a\) gives a certified zero-free ball directly. At a positive globally closest inner-wall point, the tangent to the rival wall is exactly tangent to the parallel curve and both \(a\) and \(Ta\) vanish there. Thus (3) excludes that contact even if the reference actually has exterior common zero arcs at \(\kappa\). A single real phase suffices at the central frequency.

## Assembling a uniform clearance

Choose a real ball \(B(p,2r)\) inside the bidisc and the spatial bound (3), or inside the direct nonvanishing bound as appropriate. Then for all \(k\) in the open frequency interval supplied by (1), including its center, no positive global closest contact lies in \(B(p,2r)\). Cover \(I\times\partial W\) by finitely many intervals times the half-size balls \(B(p_i,r_i)\). Any buried match throughout this band has
\[
                       \operatorname{dist}(K,\partial W)
                           \ge \min_i r_i,                              \tag{4}
\]
after also including the fixed tubular radius in the minimum. Indeed a nearest outer footpoint lies in one half-size ball at its measured frequency. A smaller clearance would put the corresponding closest material contact in the larger forbidden ball.

The estimates convert complex contour bounds and finite native jets into a clearance. For reference data with a high-order frequency zero, certifying its exact order and the contour bounds can require additional analysis. No numerical width for an unspecified host follows here. The argument for (2)–(4) uses the planar simple nodal lines. Higher-dimensional extension of the qualitative clearance uses a different hemisphere argument.
