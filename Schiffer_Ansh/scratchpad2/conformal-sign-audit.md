# Full one-wave uniqueness without a slope or length bound near the disk

Fix any one \(k\) in the closed band \(|k-129/20|\le10^{-6}\), and let a filled \(C^2\) Jordan obstacle satisfy
\[
                  \overline B_1\ \subset D\ \subset\ \overline B_{1+\delta},
                 \qquad 0\le\delta\le10^{-22}.                         \tag{1}
\]
For every prescribed incident plane-wave direction, its full complex far field identifies \(D\) among **all** admissible planar sound-soft rivals, including disconnected and protruding obstacles. Its physical conormal has fourteen cyclically alternating signs in one real projection, excluding buried rivals, and its exterior field preserves a verified collection of barriers excluding protrusions. The host has eight Dirichlet eigenvalues below \(k^2\). No bound on length, curvature or slope of its wall enters the estimates. In particular (1) includes walls with overhangs that admit no single radial graph.

This audits the qualitative conformal-strip argument and gives constants using the area identity on the whole test collar. Throughout \(U_0\) is the exact disk total field, \(U_D\) the physical field, and \(X=U_D-U_0\) on the exterior of \(D\). We use the [verified disk signs and derivative bounds](winding-example.md) at the center frequency, their [certified uniform band](near-disk-audit.md), and an [exact rational check of the transfer constants](conformal_sign_bounds_check.py). Only the wave at the chosen \(k\) is used in each uniqueness statement.

## 1. A uniform physical energy estimate

Put \(b=1.01,\ A_D=B_b\setminus D\), and let \(T\) denote the outgoing free-space Dirichlet-to-Neumann map on \(\partial B_b\). Its Fourier symbol is \(kH_n^{(1)\prime}(kb)/H_n^{(1)}(kb)\). Its real part is nonpositive by the monotonic decrease of the Hankel modulus. For \(v\) with zero trace on \(\partial D\), zero extension through \(D\) gives an \(H^1\) function on \(1<r<b\) that vanishes at \(r=1\). Radial Cauchy–Schwarz followed by integration gives
\[
        \|v\|_2\le(b-1)\sqrt{b/2}\,\|\nabla v\|_2<0.008\|\nabla v\|_2 .
\]
Thus the real part of the truncated form
\(a(v,v)=\int_{A_D}(|\nabla v|^2-k^2|v|^2)-\langle Tv,v\rangle_{\partial B_b}\)
is at least \(0.997\|\nabla v\|_2^2\), uniformly in \(D\).

Take \(g=-\chi(r)U_0\), with \(\chi=1\) up to \(1+\delta\), linear to zero at \(1+2\delta\), and zero further out. The case \(\delta=0\) is immediate. The disk bounds give \(|U_{0,r}|<800,\ |U_{0,r\theta}|<3000,\ |\nabla U_0|<810\) on \(1\le r\le b\). The last inequality uses \(U_{0,\theta}(1,\theta)=0\). In the support of \(g\), \(|U_0|\le1600\delta\) and the area is below \(13\delta\). Consequently
\[
                   \|\nabla g\|_2<8800\sqrt\delta,\qquad
                   \|g\|_2<5800\delta\sqrt\delta.
\]
The function \(X-g\) vanishes on the inner wall and satisfies \(a(X-g,v)=-a(g,v)\). Coercivity and the preceding bounds give \(\|\nabla(X-g)\|_2<8900\sqrt\delta\). In particular
\[
                  \|\nabla X\|_{L^2(A_D)}<18000\sqrt\delta,\qquad
                  \|X\|_{L^2(A_D)}<80\sqrt\delta.                       \tag{2}
\]
These estimates allow arbitrarily long or oscillating boundaries. Testing the outgoing form on the thin annulus removes the need for an obstacle-dependent resolvent estimate. [Nicholson's modulus formula](https://dlmf.nist.gov/10.9.E30)

## 2. Control of the exterior conformal coordinates

Let \(F\) be the conformal map of the unit disk exterior onto the exterior of \(D\), normalized at infinity by \(F(z)=cz+a_0+\sum_{n\ge1}a_nz^{-n}\) with \(c>0\). It extends as an orientation-preserving boundary homeomorphism and has a nonvanishing boundary derivative for \(C^2\) walls. The function \(\log(F(z)/z)\), normalized to be real at infinity, is holomorphic in the compactified exterior. Its real part on the boundary lies in \([0,\log(1+\delta)]\). Thus
\[
       1\le c\le 1+\delta,\qquad |z|\le|F(z)|\le(1+\delta)|z|.
\]
In particular the physical image of a strip \(1<|z|<1+h\) has area at most \(\pi[(1+\delta)^2(1+h)^2-1]\). The qualitative proof can use this bound and compact convergence of \(F\) and its derivatives away from the wall. Explicitly the Schwarz integral formula for the holomorphic logarithm gives \(|\log(F/z)|\le(1+2/h)\log(1+\delta)\) and \(|(\log(F/z))'|\le2\log(1+\delta)/h^2\) at \(|z|\ge1+h\). There need not be a uniform boundary derivative bound.

There is a useful direct energy estimate. The area formula on the boundary curve and Parseval on the unit circle give
\[
 \sum_{n\ge1} n|a_n|^2=c^2-|D|/\pi\le3\delta,\qquad
 |a_0|^2\le(1+\delta)^2-c^2\le3\delta .
\]
For the first equality one can take the contour \(|z|=r>1\), integrate \(\bar F\,dF/(2i)\) termwise, and decrease \(r\) to 1. Put \(\eta=10^{-5}\), \(A=\{1<|z|<1+\eta\}\); \(|A|<7\eta,\ |F(A)|<8\eta\), and \(F(A)\subset A_D\). Orthogonality of Laurent modes gives
\[
\begin{split}
 \|F'-1\|_{L^2(A)}^2
    &\le |A|(c-1)^2+\pi\sum n|a_n|^2<10\delta,\\
 \|F-z\|_{L^2(A)}^2
    &\le |A|\big[(1+\eta)^2\delta^2+|a_0|^2+\sum |a_n|^2\big]
      <49\eta\delta,\\
 \||F'|^2-1\|_{L^1(A)}
    &\le2\sqrt{|A|}\|F'-1\|_2+\|F'-1\|_2^2<0.06\sqrt\delta .
\end{split}                                                            \tag{3}
\]
The first bound measures the complex derivative; its modulus equals the Euclidean operator norm of the corresponding real differential.

## 3. Ordered weak conormal tests

For each of the fourteen disk sample angles, with the angle translated when the incidence direction rotates, let \(\psi\) be the nonnegative angular triangular tent of height 1 and half-width \(\eta\) centered there. In \(A\) take
\(\Phi(r,\theta)=(1-(r-1)/\eta)\psi(\theta)\).
Its trace vanishes on the outer reporting circle. It satisfies \(\|\Phi\|_\infty=1\) and \(\|\nabla\Phi\|_{L^2(A)}^2\le4/3+\eta/3<1.2^2\). Use the weak equation on \(A\) to test the two inner normal derivatives, \(\partial_r(U_D\circ F)\) and \(\partial_r U_0\), against the same \(\psi\,d\theta\). Their pairings differ in absolute value by at most
\[
 \|\nabla(U_D\circ F-U_0)\|_{2}\|\nabla\Phi\|_2+
      k^2\big\||F'|^2(U_D\circ F)-U_0\big\|_{1}\|\Phi\|_\infty .        \tag{4}
\]
No division by the unstable boundary derivative \(|F'|\) occurs. The first conormal measure pulled back to the parameter circle is exactly \((\partial_\nu U_D)(F(e^{i\theta}))\,|F'(e^{i\theta})|\,d\theta\).

For clarity, here are bounds for both terms of (4). The polar derivative bounds in the [disk certificate](winding-example.md) imply \(|D^2U_0|_{\rm op}<15000\) on \(1\le r\le b\). In the orthonormal polar frame the mixed entry is \(U_{r\theta}/r-U_\theta/r^2\) and the second angular entry is \(U_{\theta\theta}/r^2+U_r/r\). Two points in this annulus can be joined inside it by a radial segment and a shorter circular arc, total length at most \((1+\pi/2)\) times their Euclidean distance. This gives extrinsic Lipschitz bounds \(39000\) for \(\nabla U_0\) and \(2100\) for \(U_0\).

By conformal invariance of Dirichlet energy, \(\|\nabla(X\circ F)\|_{L^2(A)}=\|\nabla X\|_{L^2(F(A))}\). The remaining disk comparison has
\[
 \|\nabla(U_0\circ F-U_0)\|_2
 \le810\|F'-1\|_2+39000\|F-z\|_2 .
\]
Together (2)–(3) give \(\|\nabla(U_D\circ F-U_0)\|_2<22000\sqrt\delta\). In the mass term of (4), change variables for the piece \(|F'|^2X\circ F\), whose \(L^1\) norm is at most \(80\sqrt{|F(A)|\delta}\). The other pieces are bounded by \(69\||F'|^2-1\|_1\) and \(2100\sqrt{|A|}\|F-z\|_2\), using the disk pressure bound \(|U_0|<69\). The total is below \(6\sqrt\delta\). Hence each weak pairing has error below
\[
                   (1.2\cdot22000+42\cdot6)\sqrt\delta
                         <27000\sqrt\delta\le2.7\cdot10^{-7}.             \tag{5}
\]

On the disk sample arc the prescribed projected conormal has the assigned sign and magnitude greater than \(0.05\). This uses the previously certified sample margin \((2/\pi)0.13\) and \(|U_{0,r\theta}|<3000\). Its tent pairing thus has that sign with margin \(0.05\eta=5\cdot10^{-7}\). By (5) the actual pairing still has the same strict sign. A nonnegative weight then gives an actual boundary point of that sign in the conformal image of each test interval. These fourteen intervals are disjoint and have the same cyclic order independently of physical overhangs or backtracking of polar angle. The [one-wave winding test](winding-test.md) and the same square and disk comparisons as in [the explicit example](winding-example.md) finish the proof.

**What worked.** The compact-convergence and thin-strip argument is sound when it pairs *conormal measures* in the normalized conformal angle. A thin strip has controlled image area, and physical \(H^1\) bounds follow uniformly from a coercive thin annulus. The Laurent area identity yields (5) directly, with an explicit radius and no limiting procedure. The existing star-shaped residual and radial graph comparisons in [the original bound](../scratchpad/winding-error.md) and [the preceding example](winding-example.md) use slope bounds. We found no such requirement in this conformal argument. **What remains.** The radius is conservative. The conormal score itself excludes contained rivals; protrusions are addressed separately in §5.

## 4. Two-sided perturbations of a general Jordan reference

Let \(D_0\) be a fixed \(C^2\) filled Jordan obstacle. If each of finitely many disjoint boundary arcs has a specified strict sign of one scalar projection of its physical conormal somewhere, then all Jordan hosts \(D_j\) sandwiched between the inner and outer offsets \(D_{0,-t_j}\subset D_j\subset D_{0,+t_j}\), \(t_j\downarrow0\), inherit the same signs in the same cyclic order for all sufficiently large \(j\). The \(D_j\) may have arbitrarily corrugated \(C^2\) boundaries. Consequently a conormal sign-count exclusion with *strict margin* in either the host area or host eigenvalue test persists throughout such a two-sided neighborhood. This applies to a finite set of strictly signed samples; multiple conormal zeros themselves can split under perturbation.

Normalize all exterior maps \(F_j\) at infinity as above. Carathéodory kernel convergence gives \(F_j\to F_0\) locally uniformly off the boundary: every compact subset of the limiting exterior is eventually free and every interior point of \(D_0\) is eventually occupied. In particular the leading coefficients \(c_j\) and the individual Laurent coefficients converge. The sandwich implies \(|D_j|\to|D_0|\); the area identity therefore gives convergence of the squared norms of the vectors \((\sqrt n a_{j,n})_{n\ge1}\) to the corresponding squared norm for \(F_0\). Coordinatewise convergence and boundedness imply weak convergence in \(\ell^2\), so convergence of the norms gives strong convergence. It follows by the integrals in (3) that \(F_j\to F_0\) in \(H^1\) on a complete fixed conformal collar \(A\), with \(\||F'_j|^2-|F'_0|^2\|_1\to0\). All images \(F_j(A)\) lie in a fixed ball: the obstacles are bounded uniformly, and the maximum modulus principle applied to \(F_j(z)/z\) gives a uniform upper radial bound.

The physical total fields extended by zero through their respective solids satisfy \(U_j^0\to U_0^0\) in \(H^1\) of a fixed sufficiently large ball. In the Hilbert space of the [parallel-wall far-field bound](../scratchpad/soft-sandwich-linear-far-field.md), the projections for the two offsets converge strongly to the one for \(D_0\). Order-sandwiching gives the same for \(P_j\); uniform convergence of \(P_j C\) for the compact remainder \(C\), followed by inversion of \(I+P_j C\) on the fixed space, gives the asserted field convergence. This prior estimate for the physical field does not alone order the traces along rough moving walls.

Here is how to compare the conormal measures. Approximate \(U_0^0\) on the ball in \(H^1\) by a fixed smooth \(G\). By conformal invariance the gradient error after pulling \(U_j^0-G\) back by \(F_j\) is controlled by its physical energy error. For fixed \(G\), the strong \(H^1\) map convergence gives \(\nabla(G\circ F_j)\to\nabla(G\circ F_0)\) in \(L^2(A)\): split off \(DF_j-DF_0\), then use the Lipschitz bound on \(\nabla G\) and the bounded \(DF_0\) on the collar. For the mass term, change variables to bound \(\int_A |F_j'|^2|(U_j^0-G)\circ F_j|\) by a uniform factor times the physical \(L^2\) error. The remaining smooth-\(G\) mass converges by the established \(L^1\) convergence of Jacobians and \(L^2\) convergence of maps. Letting the approximation error tend to zero proves convergence of each pairing in (4) for all bounded fixed \(H^1\) tests vanishing on the collar's outer circle. This argument remains valid when some points of \(F_j(A)\) lie inside the original obstacle.

Choose nonnegative tests supported on disjoint normalized angular windows where the reference projection is strictly signed. Weak convergence retains each nonzero pairing and the boundary homeomorphisms preserve their cyclic order. The two offsets also squeeze host areas and their fixed Dirichlet eigenvalues to those of \(D_0\) by domain monotonicity and smooth collar approximation. This proves the persistence claim. The same compactness proof permits convergent incidences and convergent positive frequencies, so uniform signed margins over a compact parameter family give uniform neighborhoods by contradiction.

## 5. Exterior barriers give full uniqueness at the same explicit radius

The physical estimate (2) also transfers the [25 exterior circles, transverse segment and far region](near-disk-exterior.md) from the disk. By the coarea formula, some \(s\in[1.003,1.008]\) satisfies
\[
   \int_{|y|=s} (|X|^2+|\nabla X|^2)\,ds_y
           \le (18000^2+80^2)\delta/0.005 .
\]
This circle lies entirely outside \(D\). For \(|x|\ge1.2\) one has \(k|x-y|\ge k(1.2-1.008)>1\). The verified bounds \(|H_0^{(1)}(1)|,|H_1^{(1)}(1)|<1\) and monotonicity imply \(|\Phi_k(x-y)|\le1/4,\ |\partial_{\nu_y}\Phi_k(x-y)|\le k/4\). The outgoing Green representation outside the reporting circle gives
\[
 |X(x)|\le
 \frac{\sqrt{2\pi(1.01)}\sqrt{1+k^2}}4\,
           \sqrt{(18000^2+80^2)/0.005}\,\sqrt\delta
                 <1.1\cdot10^6\sqrt\delta\le 1.1\cdot10^{-5}.
\]
The certified disk bounds are \(|U_0|>0.002\) on the 25 circles \(r=(6+2j)/5,\ 0\le j\le24\), \(|U_0|>0.1\) on the transverse segment joining them, and \(|U_0^s|<0.929\) on the far region \(r\ge54/5\). The error is smaller than all three nonvanishing margins. Their union is path-connected, unbounded, contained in the physical exterior, and free of zeros of \(U_D\). [Interval verifier](near_disk_exterior_check.py)

A first contact with any equal-data rival along this set would force the physical total field to vanish, so all these barriers belong to the unbounded common exterior \(G\). A rival protrusion would give a nonempty bounded component of \(E_D\setminus\overline G\) confined to one annulus of width at most \(2/5\) and inner radius at least 1. Here \(B_1\subset D\) deals with the innermost annulus, independently of the geometry of \(\partial D\). The physical Helmholtz field has zero trace along this component's boundary from the true condition or equality in \(G\). A nonzero scalar quadrature belongs to \(H^1_0\) by truncating away from its zero boundary values. The radial Dirichlet Rayleigh quotient on the annulus is at least \((5\pi/2)^2-1/4>k^2\), contradicting its eigenfunction equation. The [full barrier argument](near-disk-exterior.md) gives these steps also for touching walls. Thus the rival is contained, and §3 rules it out unless it equals \(D\).

The same constants work throughout the [closed frequency band](near-disk-audit.md). All disk pressure, derivative, conormal-sign and eigenvalue bounds used in §§1–3 hold there, and \(k^2<42\). On the compact circles and transverse segment the disk field changes by at most \(1100\cdot10^{-6}\) relative to the center; the upper bound for its far-region scattered modulus increases by at most the same amount. Adding the physical error \(1.1\cdot10^{-5}\) leaves strictly positive margins. The fixed radial energy bound still exceeds \(k^2\).

**What worked.** A single free reporting circle transfers the measured disk barriers to any wall in (1). Neither the conormal on the reporting circle nor the true wall's length needs a pointwise bound. **What remains.** The quantitative result applies to (1) throughout the displayed band and its scaled copies; the complete collection of nonvanishing barriers for arbitrary shapes or frequencies is not known here.
