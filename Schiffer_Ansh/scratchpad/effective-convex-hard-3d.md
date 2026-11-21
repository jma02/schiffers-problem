# A numerical acoustic diameter for convex hard obstacles in three dimensions

If a bounded convex \(C^2\) hard obstacle in \(\mathbb R^3\) satisfies \(k\operatorname{diam}(D)\le1/500\), then for every incident direction its unit plane-wave scattered field has supremum less than one over the whole closed exterior. Consequently every equal-data rival lies inside \(D\). Each of the explicit convex [walls without analytic arcs](dense-ridge-hard-solids.md) at this scale is identified among all admissible \(C^2\) rivals, with no prior boundary type or diameter for the rival. For any true convex \(D\) at this scale the conclusion also identifies it among every convex hard rival, by reversing the containment after the rival's diameter is bounded by the true one.

Scale to \(k=1\); take the origin in \(D\), normalize the constant incident phase, and put \(a=\operatorname{diam}(D)\le1/500\). Thus \(D\subset B_a\). Work on \(\Omega=B_1\setminus\bar D\). Write \(w=U-e^{id\cdot x}\), \(M=\int_\Omega|w|^2\), \(G=\int_\Omega|\nabla w|^2\), \(B=\int_{\partial B_1}|w|^2\).

## 1. Coercivity on the fixed unit ball

Convexity and \(0\in D\) give \(x\cdot\nu_D\ge0\). Integration of \(\operatorname{div}(x|w|^2)\) hence implies \(3M\le B+2\sqrt{MG}\), or \(M\le2B/3+4G/9\). The outgoing unit-frequency DtN on \(\partial B_1\) has \(\Re\Lambda\le-I\). Indeed each spherical multiplier is \(h_l^{(1)\prime}(1)/h_l^{(1)}(1)\) and \(r^2|h_l^{(1)}(r)|^2\) is a polynomial in \(r^{-2}\) with nonnegative coefficients, giving \(\Re(h_l'/h_l)(1)\le-1\). [DLMF 10.49.17–18](https://dlmf.nist.gov/10.49#iv)

The real part of the outgoing form on \(w\) is therefore at least \((B+G)/3\). On outward normals of length \(1/2\), convexity makes the normal-coordinate Jacobian at least one and the rays are disjoint. The interval trace estimate gives \(\|w\|_{L^2(\partial D)}^2\le4M+G\le(11/3)(B+G)\). For area, integrating \(\int_{\partial D}|\nu\cdot\omega|=2|\pi_{\omega^\perp}D|\) over all directions gives \(|\partial D|\le4\pi a^2\). The inner Neumann load has modulus at most one. Applying these inequalities to the weak identity yields
\[
 (B+G)^{1/2}\le 3\sqrt{(11/3)4\pi}\,a<21a,\qquad M^{1/2}<18a.
\]

## 2. The free annulus and the far exterior

For \(1/4\le |x|\le7/8\), the ball of radius \(\rho=1/8\) about \(x\) lies in the truncated free region. The Helmholtz spherical mean identity, integrated in the radius, is
\[
   4\pi(\sin\rho-\rho\cos\rho) w(x)=\int_{B_\rho(x)}w.
\]
Since \(\sin\rho-\rho\cos\rho=\int_0^\rho t\sin t\,dt\ge(1-\rho^2/6)\rho^3/3\), the evaluation constant multiplying \(M^{1/2}\) is at most \(|B_\rho|^{-1/2}/(1-\rho^2/6)<11.2\). Hence \(|w|\le202a\) on the annulus.

Let \(\chi\) rise from zero to one on \(1/4\le|x|\le1/2\) according to \(3t^2-2t^3,\ t=4(|x|-1/4)\). Then \(|\nabla\chi|\le6\), \(|\Delta\chi|\le144\) almost everywhere. The radial cutoff is \(C^{1,1}\) and has no surface terms in its second weak derivative. The free outgoing representation of \(\chi w\) has forcing \(2\nabla\chi\cdot\nabla w+(\Delta\chi)w\), up to sign. Whenever \(|x|\ge7/8\), the contributing kernel is bounded by \(1/(4\pi(3/8))\). It follows that
\[
 |w(x)|\le\frac{2}{3\pi}|B_{1/2}|^{1/2}(12\cdot21+144\cdot18)a<445a.
\]

## 3. The Neumann comparison at the inner wall

For \(x\in B_{1/4}\setminus\bar D\) put \(t=\operatorname{dist}(x,D)\), \(h=\cos(9t/8)\). Convexity gives \(\Delta t\ge0\); the nearest-point normal chart is regular throughout the exterior for a convex \(C^2\) solid. Thus \(\partial_{\nu_D}h=0\) and \(Lh=(-\Delta-1)h\ge0\). As \(t\le|x|<1/4\), \(1\ge h\ge h_0=0.96\).

For arbitrary \(\theta\) write \(v=\Re(e^{-i\theta}U)\), \(c=\cos\theta\), \(\eta=1/4+202a\). On the outer face \(|v-c|\le\eta\). With \(A=(1+\eta)/h_0\), the function \(b=c+\eta+A(h-h_0)\) satisfies \(Lb\ge-(c+\eta)+Ah_0\ge0\), \(\partial_{\nu_D}b=0\), and \(b\ge v\) on the outer face. Positive supersolution \(h\) justifies comparison for \(L\): dividing the difference by \(h\) changes the operator into divergence form with coefficient \(h^2\), nonnegative zero-order coefficient \(hLh\), and homogeneous Neumann data on the inner face. Testing the negative part gives \(v\le b\). Since this holds for all \(\theta\),
\[
 |U(x)-1|\le \eta+A(1-h_0)=\frac{\eta+1-h_0}{h_0}.
\]
Consequently \(|w(x)|\le1/4+(1/4+202a+0.04)/0.96\). At \(a=1/500\) this is less than \(0.974\), the annular bound is at most \(0.404\), and the far bound is less than \(0.89\). This proves the global strict phase bound.

**What worked.** The three estimates have numerical constants independent of the material surface. A rotated real-component comparison controls the complex modulus on the inner wall without an extra factor of \(\sqrt2\). **Limitation.** The sufficient radius \(1/500\) is conservative; none of these estimates claim optimality.
