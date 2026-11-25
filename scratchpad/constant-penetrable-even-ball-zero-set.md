# Real zeros inside a homogeneous penetrable ball in even dimensions

Let \(n=2+2p\), \(p\ge1\) integral. A ball of radius \(a\) centered at the origin has interior wave number \(\kappa=\sqrt{k^2-V}\), with \(0<V<k^2\), exterior wave number \(k\), and continuity of the field and its ordinary radial derivative. Use the incident wave \(e^{ikx}\), where \(x\) is the signed coordinate along incidence. Write \(y\) for the signed perpendicular coordinate in a meridian plane. The physical interior total admits an entire continuation \(U(x,y)\), even in \(y\).

The real meridian zeros of this continuation are discrete. In the physical ball the zero set is consequently a locally finite union of rotational orbits of codimension at least two. In fact it has only finitely many such orbits in the entire closed ball. No open smooth wall patch can be contained in it. This conclusion concerns the regular interior determination of the transmitted field.

## Raising the dimension

Use \(r=(x^2+y^2)^{1/2}\), \(\mu=x/r\) on the real meridian. For the angular operator at fixed \(r\) put
\[
             L=r^{-1}\partial_\mu=\partial_x-xD,\qquad
             D=y^{-1}\partial_y.
\]
Division by \(y\) in \(D\) is removable on even entire functions. Since \(Lr=0\), \(L^p=r^{-p}\partial_\mu^p\). If \(U_{2,+}\) denotes the two-dimensional physical total, the \(n\)-dimensional total is \((ik)^{-p}L^pU_{2,+}\) on each side of the sphere. For the complex-conjugate physical solution the normalization is \((-ik)^{-p}\). For example the two-dimensional term \(Z_m(qr)T_m(\mu)\) becomes a multiple of \(r^{-p}Z_m(qr) C_{m-p}^{p}(\mu)\) for \(m\ge p\) and vanishes for \(m<p\). Here \(Z_m\) can be \(J_m\) or \(H_m^{(1)}\), and \(\partial_\mu^pT_m=m2^{p-1}(p-1)!C_{m-p}^{p}\). The radial factors satisfy the \(n\)-dimensional Helmholtz equation of angular degree \(m-p\). Regular interior waves remain regular, and the outgoing radial factors remain outgoing. Equivalently the exterior far-field expansion of the axial scattered solution can be differentiated \(p\) times in \(\mu\), then multiplied by \(r^{-p}\). Uniform derivatives through \(\mu=\pm1\) follow from the smooth even angular expansions there, or convolution with the outgoing kernel on a fixed enclosing circle. At \(r=a\), \(\partial_\mu^p\) differentiates the two equal traces tangentially. The extra radial derivative of \(r^{-p}\) also multiplies equal traces. The incident field becomes itself after the normalization. Transmission uniqueness therefore gives the identity. Even entire meridian series extend to all Cartesian variables on substituting \(\sum_{\ell=2}^n x_\ell^2\) for \(y^2\).

We use the [two-dimensional coefficient representation](constant-penetrable-disk-zero-set.md). In notation useful here let \(\rho=k/\kappa>1\), \(A=\kappa(\rho+\rho^{-1})/2\), and \(B=\kappa(\rho-\rho^{-1})/2>0\). For \(s=\pm1\) the two interior determinations in dimension two have a term
\[
                       2e^{isAx}\cosh(By).
\]
The remaining terms are integrals of \(e^{is c x}\cosh(b y)\) against an integrable complex density, with \(c=\kappa\cosh u,\ b=\kappa\sinh u,\ 0<u<\log\rho\), and real-direction Herglotz integrals with \(L^1\) density. Reflect the real-direction density about the incidence axis so that its meridian factors can be written \(e^{is c x}\cos(b y)\), where \(|c|,|b|\le\kappa\). This symmetrization preserves the even field. In the first integral the axial-frequency pushforward is absolutely continuous: \(u\mapsto\kappa\cosh u\) is a diffeomorphism on the open interval. In a real-direction integral use the two monotone semicircles of \(c=\kappa\cos\theta\) with their endpoints omitted. Integrability is unchanged by the possibly unbounded densities at those endpoints. Write \(U_s=(isk)^{-p}L^pU_{2,s}\). The integrations allow this finite differentiation locally uniformly, also at \(y=0\).

## Uniform escape in the signed meridian

For real \(y\) with \(|y|\to\infty\) and any complex \(x\), choose \(s\) with \(s\Im x\le0\). Acting on a single exponential gives
\[
 L^p e^{iscx+\sigma b y}
 =e^{iscx+\sigma b y}\left\{(isc-\sigma b x/y)^p+
     O_p\!\left((1+|x/y|)^p/|y|\right)\right\},\qquad \sigma=\pm1 .
\]
The error is uniform for bounded \(b,c\), \(|y|\ge1\); the same bound applies to purely imaginary \(b\) for the cosine terms. To see it, put \(t=x/y,\ v=1/y\). On polynomial factors \(Lt=(1+t^2)v\) and \(Lv=tv^2\). Repeated differentiation gives the stated leading term and terms of degree at most \(p\) in \(t\) containing a positive power of \(v\). For the dominant endpoint exponential use \(\sigma=\operatorname{sign}y\). Then
\[
             |isA-Bx/|y||\ge c_0(1+|x/y|)
\]
since its imaginary part has magnitude \(A+B|\Im x|/|y|\), and its real part is \(-B\Re x/|y|\). The opposite endpoint exponential is smaller by \(e^{-2B|y|}\) up to fixed polynomial factors already controlled by this lower bound. Relative to the dominant term the evanescent integrals are bounded by a constant times the integral of \(e^{-(B-b)|y|}\) against their total variation, since \(c<A\). This tends to zero by dominated convergence, uniformly in \(x\). The real waves gain \(e^{-B|y|}\), also uniformly. Thus for some \(Y\) depending on the fixed configuration there are no common zeros of \(U_+,U_-\) at any complex \(x\) and real \(|y|>Y\).

On a compact subset of the complex \(y\)-plane use instead the large-\(|x|\) identity
\[
 L^p[e^{iscx}f(y)]
     =e^{iscx}\big[(-x)^p D^pf(y)+O_K((1+|x|)^{p-1})\big].
\]
It follows by induction from \(L=\partial_x-xD\); even cosines and hyperbolic cosines with bounded frequencies have all the required \(D\)-derivatives uniformly bounded on compact sets, including those containing zero. Put
\[
                       Z=\{y\in\mathbb C:D^p\cosh(By)=0\}.
\]
This is discrete and disjoint from the real axis: the power series in \(y^2\) after \(p\) applications of \(D\) has strictly positive coefficients including its constant. For compact \(K\Subset\mathbb C\setminus Z\) the leading endpoint term consequently has modulus bounded below by \(c_K|x|^p e^{A|\Im x|}\) with the chosen sign. If \(|\Im x|\to\infty\), all other leading terms are smaller by dominated convergence from \(c<A\) and \(|c|\le\kappa<A\). If \(\Im x\) stays bounded, take a subsequence with \(\Im x,y,s\) convergent and \(|\Re x|\to\infty\). After division by \(x^p\), all remaining leading integrals tend to zero by the Riemann–Lebesgue lemma in the axial frequency \(c\). The compact-parameter change of their integrable amplitudes costs \(o(1)\) by dominated convergence. The lower-degree errors are \(o(1)\) after the same division. Thus common zeros above \(K\) have bounded \(x\).

## The common zero set

Above \(\mathbb C\setminus Z\) the common zero set of the two entire determinations projects properly to the \(y\)-plane: the preceding boundedness above compact sets and closedness suffice. Each fiber is finite, since it is compact and at least one of the two entire functions in \(x\) does not vanish identically there, by the large-\(|x|\) estimate. If a component were positive-dimensional, its projection would be a positive-dimensional analytic subset of the connected Riemann surface \(\mathbb C\setminus Z\), by the proper mapping theorem and finite fibers, and hence the whole surface. The empty fibers at large real \(|y|\) exclude this. The common zero set is therefore discrete over the entire real \(y\)-axis. On the real meridian the minus determination is the conjugate of the plus determination. Compactness of the closed physical meridian disk now gives the stated finite orbit count there.

## A constant core beneath radial layers

The interior conclusion also holds in a constant core \(0\le r<a_0\) with \(0<\kappa<k\), surrounded by any fixed bounded, real, compactly supported radial potential. Indeed the planar algebra-valued radial Volterra equation in the coefficient proof only requires bounded \(q^2(r)=k^2-V(r)\) up to the fixed exterior matching radius. Its normalization at the center is still the regular Bessel factor at \(\kappa\). The squared-factorial estimate on the exterior scattering coefficients still follows from the bounded outgoing volume inverse on the full support ball and the two regular incident Bessel factors. Hence exactly the same endpoint atom and integrable representation hold for the interior determination in the core. Angular differentiation at fixed radius commutes with a bounded radial coefficient, in the radial equations in the weak sense, and the same regular and outgoing selection identifies the dimension-raised physical wave. The preceding zero-set proof therefore applies to the core's entire continuation.
