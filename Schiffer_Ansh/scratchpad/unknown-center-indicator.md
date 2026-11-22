# Recovering point singularities from one far pattern

Fix \(k>0\) and \(N\ge2\). Let \(F\ne0\) be the exact far pattern of a radiating field in an exterior region. Its physical source can be an obstacle or a compactly supported effective source. The far integral extends \(F\) from the real sphere to the complex unit quadric \(Q=\{\omega\cdot\omega=1\}\). All exponential growth below is measured in the usual Hermitian norm on \(\mathbb C^N\).

## 1. Find an unknown center without searching over possible translations

Assume there is a \(c\in\mathbb R^N\) for which \(G_c(\omega)=e^{ikc\cdot(\omega-d)}F(\omega)\) has minimal linear exponential type on \(Q\), meaning \(\log^+|G_c(\omega)|=o(|\omega|)\) uniformly at infinity. The fixed real \(d\) only contributes a constant of modulus one. Choose a real unit \(e\) with \(F(e)\ne0\), and a real unit \(v\perp e\). Use the complexified great circle

\[
 \omega(z)=\tfrac12(z+z^{-1})e+\tfrac1{2i}(z-z^{-1})v,\qquad z\in\mathbb C^* .
\]

The restriction \(g(z)=G_c(\omega(z))\) is holomorphic and nonzero as a function because \(g(1)\ne0\). Let \(m_g(t)\) be the circular mean of \(\log|g|\) on \(|z|=e^t\). This is a finite convex function of \(t\) by the annular Jensen formula, including when \(0\) is an essential singularity. A supporting line at \(t=0\) gives \(m_g(t)\ge -C(1+t)\) for \(t\ge0\). The positive part of \(\log|g(Re^{i\theta})|\) has supremum \(o(R)\). Subtracting the mean from twice the integral of the positive part gives

\[
 R^{-1}\log|g(Re^{i\theta})|\longrightarrow 0
 \quad\text{in }L^1(0,2\pi).
\]

Isolated circle zeros have integrable logarithms and cause no exception to this limit. Since \(\Im\omega(Re^{i\theta})=\tfrac12(R-R^{-1})(e\sin\theta-v\cos\theta)\), the corresponding limit for \(R^{-1}\log|F|\) is \(k(c\cdot e\sin\theta-c\cdot v\cos\theta)/2\). In particular

\[
\begin{split}
 c\cdot e &= \frac{2}{k\pi}\lim_{R\to\infty}\frac1R\int_0^{2\pi}
                 \log|F(\omega(Re^{i\theta}))|\sin\theta\,d\theta,\\
 c\cdot v &=-\frac{2}{k\pi}\lim_{R\to\infty}\frac1R\int_0^{2\pi}
                 \log|F(\omega(Re^{i\theta}))|\cos\theta\,d\theta .
\end{split}
\]

An orthonormal basis of \(e^\perp\) gives every component of the unique candidate \(c\). Test minimal type for this candidate to obtain an iff procedure. The limits of just these first moments supply a candidate, since patterns of positive centered type can have the same first moments.

### A test using the round harmonic blocks

Let \(P_l\) denote round degree \(l\). Then \(G\) has minimal linear exponential type if and only if

\[
 \limsup_{l\to\infty}(l!\,\|P_lG\|_{L^2(S^{N-1})})^{1/l}=0. \tag{1}
\]

In the forward direction from (1) to growth, complex spherical polynomial evaluation costs at most \((C(1+|\omega|))^l\) times a polynomial in \(l\). For example the addition formula at \((\omega,\bar\omega)\) bounds the evaluation norm by the square root of a Gegenbauer polynomial at \(|\omega|^2\) times a fixed polynomial in \(l\). The elementary circle version gives the same estimate for \(N=2\). Summing \(\epsilon^l(C(1+|\omega|))^l/l!\) and taking arbitrarily small \(\epsilon\) proves minimal type.

For the converse use normalized Haar probability on \(O(N)\). At \(Q_0\in O(N)\), let \(a_l(Q_0)\) be the coefficient of \(z^l\) in \(G(Q_0\omega(z))\). The Laurent integral on \(|z|=R\ge1\) bounds it uniformly by \(C_\epsilon e^{\epsilon R}R^{-l}\), since \(|\omega(z)|\le R\). The contribution of \(P_lG\) is orthogonal in \(L^2(O(N))\) to those from all other degrees, by irreducibility and inequivalence of the round harmonic representations (using \(O(2)\) also treats the two circle signs). This statement can be applied first on \(|z|=1\), where the real-sphere expansion converges smoothly, then the Laurent integral is independent of \(R\). On the degree-\(l\) space, the identity-frame coefficient functional \(L_l\) has norm at least a positive dimensional constant: its value on \((x\cdot e+i x\cdot v)^l\) is one, whereas the real \(L^2\)-norm of this harmonic polynomial is at most \(|S^{N-1}|^{1/2}\). Schur orthogonality therefore gives

\[
 \|P_lG\|_2\le C\sqrt{\dim\mathcal H_l}\,\|a_l\|_{L^2(O(N))}
       \le C_\epsilon\sqrt{\dim\mathcal H_l}\,e^{\epsilon R}R^{-l}.
\]

Take \(R=l/\epsilon\), use Stirling, and then let \(\epsilon\) decrease to zero. This proves (1).

The condition is strictly less restrictive for abstract radiating data than \(C^{l+1}/(l!)^{1+\delta}\) for any fixed \(\delta>0\). For example assign one unit harmonic per degree coefficient \(1/[l!(\log(l+2))^l]\). The resulting far pattern is radiating by the outgoing series argument below. No example here asserts that a bounded sound-soft obstacle realizes this particular pattern.

**What worked.** A circular logarithmic mean supplies a quantitative lower bound on the centered modulus despite possible angular zeros. The resulting two linear moments identify the translation in every dimension. This test requires analytically continued exact complex data. A nonround confocal ellipsoid's two-factorial bound in its own angular basis does not by itself imply (1) in the round basis.

## 2. Interpret the center geometrically

Under (1) the outgoing solution with far field \(F\) extends as a single-valued real analytic Helmholtz field to \(\mathbb R^N\setminus\{c\}\). To see this, expand in centered spherical waves. On every compact interval \(0<r_0\le r\le r_1\), the inverse far radial multiplier of degree \(l\) costs at most \(C_{r_0,r_1}^{l+1}l!\), by the Hankel recurrence starting with the two fixed orders. Derivatives add polynomial factors by the derivative recurrence or local Cauchy estimates. The locally uniformly convergent series agrees with the physical exterior solution by its far pattern and Rellich's theorem.

Conversely, an outgoing Helmholtz solution single-valued throughout that punctured space has minimal centered type. For any \(\rho>0\) its far field has a Green representation on \(\partial B(c,\rho)\). Once translated, the far integral and its single normal derivative cost at most \(C_\rho(1+|\omega|)\exp(k\rho|\Im\omega|)\) with no restriction on the fixed constant \(C_\rho\). Arbitrarily small fixed \(\rho\) yield minimal type.

For \(F\ne0\) the center is a genuine singularity, since an entire radiating field is zero. Thus \(c\in\overline D\) for every generating obstacle \(D\) with connected exterior. Otherwise the physical field on that exterior agrees with the continuation on the exterior with one point removed, which is still connected, and supplies an extension across \(c\). If \(\partial D\) is real analytic near \(c\) with homogeneous Dirichlet or Neumann condition on the total field, analytic elliptic boundary regularity gives a local analytic extension across the wall. The known plane incident field is entire, so this extends the scattered field too. Consequently a generator with analytic wall has \(c\in D\).

**What worked.** The coefficient threshold is exactly the existence of an exterior continuation down to one spatial point. It certifies containment in each generating solid, including nonconvex rivals. The argument gives no decision on boundary membership for a general \(C^2\) wall.

## 3. Finitely many isolated singularities of arbitrary order

Suppose the measured radiating solution has a single-valued continuation on \(\mathbb R^N\setminus S\), where \(S=\{c_1,\ldots,c_m\}\) is its finite set of genuine singularities. Green's formula outside disjoint small balls splits

\[
 F(\omega)=\sum_{j=1}^m e^{-ikc_j\cdot\omega}G_j(\omega).
\]

The \(j\)-th summand is the far integral over the \(j\)-th sphere. It is independent of its sufficiently small radius, by Green's identity in an annulus. Thus \(G_j\) has minimal centered type by the same arbitrary-radius bound. Each summand has a single-site outgoing continuation by Experiment 2. If it vanished, the sum of the others would extend the original field regularly across \(c_j\). All \(G_j\) are nonzero. The splitting with distinct fixed sites is unique for the same reason, since any difference at a single site would extend across that site as the negative sum of the others.

The following data functional recovers the complete convex hull of \(S\). For every real unit \(p\) write

\[
 \mathcal H_F(p)=\lim_{\delta\downarrow0}\limsup_{t\to\infty}t^{-1}
 \log\!\sup_{\substack{|p'-p|<\delta,\ |p'|=1\\|u|=1,\ u\perp p'}}
 \left|F\left(\sqrt{1+t^2}\,u+itp'\right)\right|.
\]

Then \(\mathcal H_F(p)=k\max_j c_j\cdot p\). For the upper bound, use the finite sum and the uniform minimal-type estimates, then the continuity of the support function. For the lower bound, start arbitrarily close to \(p\) at a direction \(p_0\) with a unique maximizer \(c_j\). Choose an oriented real great circle with \(p_0\) on it and \(G_j\) nonzero as a restriction. This is always possible: circles through \(p_0\) cover the whole real sphere, and \(G_j\) is nonzero somewhere on that sphere. Parametrize this circle with a frame \(e,v\) whose \(z=1\) direction gives \(G_j(e)\ne0\). On a short interval of \(\theta\), the imaginary directions \(p'=e\sin\theta-v\cos\theta\) approach \(p_0\) and \(c_j\) beats every other site by a uniformly positive gap. Set \(R=t+\sqrt{1+t^2}\). The centered logarithm divided by \(t\) tends to zero in \(L^1_\theta\), so for every sufficiently large \(t\) some angle in this interval has \(|G_j(\omega(Re^{i\theta}))|\ge e^{-\epsilon t}\). The other terms have the uniform upper bound \(e^{t(kc_h\cdot p'+\epsilon)}\). For \(\epsilon\) smaller than a quarter of the gap in the exponents, the \(j\)-th term dominates the whole sum at that angle. Shrink the interval, take arbitrarily small \(\epsilon\), then use density of the directions with a unique maximizer and continuity of \(\max c_j\cdot p\). This proves the equality including directions exposing an entire face.

Each exposed vertex \(c_j\) is now determined. Its local germ in a punctured neighborhood is determined by continuation from the open exterior supporting half-space along paths avoiding the other finitely many sites. Small-sphere Green integration gives the unique pattern of that site; every sufficiently small radius gives the same result. In terms of data determination, one can equivalently take the germ reached along a supporting normal and the limit of these integrals as the radius tends to zero. Subtract the determined vertex contributions and repeat with the remaining pattern. Each nonempty finite set has an exposed vertex, so after finitely many rounds every site and its outgoing component are determined, including sites initially inside the convex hull. The point-containment conclusion in Experiment 2 holds for every site because removing a finite set preserves the connectedness of an exterior open set in \(N\ge2\).

**What worked.** Taking a supremum over a small neighborhood of the imaginary direction prevents cancellation in the exact indicator. A unique leading site supplies a lower bound despite essential singularities and zeros of its centered angular prefactor. The classical convex scattering support of Kusiak and Sylvester supplies the related background for general compact sources. Here finite single-valued singular sets also permit isolation of the individual contributions and force inclusion of the sites in each actual generating solid. [Kusiak and Sylvester, *The scattering support*](https://onlinelibrary.wiley.com/doi/10.1002/cpa.3038)

For a \(C^\infty\) sound-soft wall every point of nonanalyticity of its boundary germ belongs to \(S\). Indeed, at a wall point outside \(S\), the continued total field vanishes on the local smooth hypersurface. Its nontrivial real analytic component and Malgrange's graph theorem make that hypersurface analytic, even at a critical zero. Thus a physical soft obstacle with two distinct nonanalytic wall germs cannot have a pattern of minimal round exponential type about any center. A wall with infinitely many nonanalytic germs cannot have any finite single-valued singular set. [Boundary regularity argument and primary source](nodal-marker-regularity.md)

**Where it stops.** A general exterior may have a branched continuation or a positive-dimensional singular set. The finite-site argument gives no unconditional boundary reconstruction for such a field. Recovering analytic continuation and arbitrarily large complex directions from noisy finite samples would require additional stability estimates.

## 4. Numerical check of signs, normalization and leading-site selection

The deterministic [small Python test](unknown_center_check.py) evaluates the formulas with \(\omega_x+i\omega_y=z\). Each centered summand has a factor \((1+e^{2/z})(3+\cosh\sqrt{a_jz})\), \(a_j>0\), which has minimal linear type and grows at order \(1/2\) near large \(z\). For the one-site example the specified center is \((0.55,-0.8)\); for the four-site example one center is in the interior of the triangle formed by the other three. The hull column is the largest absolute error in 51 fixed support directions in this example. The proof's neighborhood regularization also allows potential cancellations on other directions.

| Angular radius | Inferred first coordinate | Inferred second coordinate | Maximum hull error |
| ---: | ---: | ---: | ---: |
| 16 | 0.547852 | −0.860294 | 0.269595 |
| 256 | 0.549992 | −0.819790 | 0.054043 |
| 4096 | 0.550000 | −0.804939 | 0.013506 |
| 16384 | 0.550000 | −0.802464 | 0.006753 |

**What worked.** Both signs in the one-center moment formula agree with the prescribed center, and the support values approach those of the triangle. At the largest radius the second coordinate still has an error of \(0.002464\) due to the order-\(1/2\) centered prefactor. The direct synthetic evaluation bypasses the analytic continuation that would be required from real measurements.
