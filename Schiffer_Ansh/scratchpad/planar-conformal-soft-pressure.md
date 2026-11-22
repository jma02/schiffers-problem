# Conformal and shear multipliers for one soft plane wave

## Experiment 1. Independent checks of the affine pressures

In the affine identity put \(H=(A+A^T)/2,\ s=d^THd,\ B=2H-sI\). The uncorrected Rellich stress has gradient quadratic part \(2H-(\operatorname{tr}A)I\) and mass coefficient \(k^2\operatorname{tr}A\). Adding \((\operatorname{tr}A-s)\Re(\bar U\nabla U)\) supplies the required \(B\) and mass coefficient \(k^2s\). Since \(Bd\) is constant, the current correction with scalar \(x\cdot Bd\) completes the demodulated square exactly. A disjoint measuring cell can use its own center. In the convention where \(P_b\) already contains \((n-2)\Re(\bar U\nabla U)\), its additional coefficient is one in every dimension.

For the planar arbitrarily rapid rotation limit, choose maximum-radius points of the compact closures. Each inward spiral starting there belongs to its own closure. A radial line meets the spiral at all radii of the appropriate geometric progression. The radial one-dimensional Poincaré estimate on a compact subannulus has uniformly bounded weight ratios and maximum interval length \(O(|\omega|^{-1})\). Since the zero extensions are continuous, their radial traces vanish at the mesh points for almost every line. Fixed-ball \(H^1\) compactness prevents remaining \(L^2\) mass concentration at the limiting circumference or center. The contradiction with an \(H^1\) jump across the circumference therefore holds. For the separated star-shaped components the offset of a star-shaped closure by \(\overline B_h\) is star-shaped about the entire \(h\)-ball about its center, using convex combinations of the two offset vectors. Disjoint smooth enclosing collars provide a valid physical outer trace for each component's separate pressure.

**What worked.** No uniform angular-speed bound or common star center is needed in the stated settings. **Limit.** Rays do not give the same complete radial mesh for arbitrary rotations in dimension three.

## Experiment 2. An example requiring a genuinely nonaffine multiplier

Let \(x=(z,y)\) in the plane, \(d=e_z\), \(\varphi(y)=\epsilon(y^2+y^4)\), and shear shrinking ellipses with semiaxes \(h,1\) by \((z,y)\mapsto(z+\varphi(y),y)\). Their pushforward dilation generator is \(X=x+g(y)d\) with \(g=y\varphi'-\varphi\). On a fixed measuring ball containing these bodies, \(\sup |g'|<1\) for small fixed \(\epsilon>0\). The shear identity is coercive. More generally for \(X=x-b+g(x)d\), real smooth \(g\), the same phase correction \(x\cdot d+g\) and scalar correction \(n-1\) give the quadratic matrix
\[
 B=I+d\otimes\nabla g+\nabla g\otimes d-(d\cdot\nabla g)I,\qquad
 Bd=d+\nabla g,\quad\lambda_{\min}(B)=1-|\nabla g|.
\]
This identity follows from the pointwise first-derivative Rellich formula, also if \(g\) depends on \(z\).

No nonzero outward affine vector field exists on these sheared ellipses for sufficiently small \(h\). Otherwise normalize the finite-dimensional coefficients of a sequence to norm one, extract a nonzero limit field \(V\), and use continuous dependence of its inward flow. The sign on each \(C^2\) wall makes the corresponding inward field's flow preserve the closure, including when there is tangency (equivalently use a signed distance and Grönwall). The limiting arc \(S=\{(\varphi(y),y):|y|\le1\}\) is preserved for all positive time, so \(V\) is tangent along its interior. Writing its components \(V_1=a_{11}z+a_{12}y+c_1,\ V_2=a_{21}z+a_{22}y+c_2\), tangency gives
\[
     a_{11}\varphi+a_{12}y+c_1=\varphi'(a_{21}\varphi+a_{22}y+c_2).
\]
The degree-seven term gives \(a_{21}=0\), degree-four gives \(a_{11}=4a_{22}\), degree-three gives \(c_2=0\), and degree-two gives \(a_{11}=2a_{22}\). The remaining coefficients vanish as well.

**What worked.** A quartic bend destroys every affine flow along the collapsed axis, while the nonlinear measured pressure stays coercive. **Limit.** Positive coercivity controls demodulated energy by the observed flux. Passing a particular numerical inverse threshold is an additional data condition.

## Experiment 3. A sharp restriction on pure conformal completions

In the plane let \(X\) be holomorphic in the fluid and \(a=\Re X'\). Identify its real and imaginary parts with its Cartesian components. The usual real stress \(P=2\Re[(X\cdot\nabla\bar U)\nabla U]+X(k^2|U|^2-|\nabla U|^2)\) has \(\operatorname{div}P=2k^2a|U|^2\). Correct it with
\[
 m\Re(\bar U\nabla U)-\tfrac12|U|^2\nabla m-2k\chi\,\Im(\bar U\nabla U)
\]
for real smooth \(m,\chi\). The divergence is
\[
 m|\nabla U|^2+\left((2a-m)k^2-\tfrac12\Delta m\right)|U|^2
       -2k\nabla\chi\cdot\Im(\bar U\nabla U).
\]
For a pointwise positive semidefinite form with the pure incident plane wave in its kernel, at points where \(m>0\), the linear coefficients enforce \(\nabla\chi=md\). The mass gives \(a=m+\Delta m/(4k^2)\). Locally \(m\) depends only on \(s=d\cdot x\), so the harmonic function \(a\) also depends only on \(s\) and must be affine in \(s\). Thus a purely conformal exact completion of this form only gives holomorphic \(X\) of degree at most two, locally and hence throughout the connected fluid. In particular the general exterior Riemann map cannot yield a pointwise plane-wave-null positive identity through these two scalar corrections alone.

There is a weaker shape-dependent variational version. Let \(f\) be a normalized conformal map of the exterior disk onto the exterior of a simply connected \(C^{2,\alpha}\) true wall. On the fluid put \(X(f(w))=wf'(w)\), hence \(a(f(w))=1+\Re(w f''/f')\). This field is outward on the true wall with \(X\cdot\nu_D=|f'|\). Set \(m=1,\ \chi=s\). On \(\Omega=W\setminus\bar D\) put
\[
c_D=\sup_{\psi\in H^1(\Omega),\,\psi|_{\partial D}=0,\ \psi\ne0}
       \frac{2k^2\int_\Omega (1-a)_+|\psi|^2}{\int_\Omega|\nabla\psi|^2}.
\]
If \(c_D<1\), interior integration gives \((1-c_D)\int_\Omega|\nabla(e^{-iks}U)|^2\le Q\), where \(Q\) is the corrected outer flux. This follows by applying the definition of \(c_D\) to the demodulated field, then dropping the outward wall pressure and the nonnegative remainder of the potential. Coupling the energy to the same cutoffs as the constant-multiplier volume test yields a sufficient condition when the true map and a bound on \(c_D\) are known.

**What worked.** Conformal multipliers always allow a positive wall pressure for a sufficiently regular simply connected true obstacle. **What failed.** Their interior mass error has variable sign in general. The variational absorption involves the true map and domain, so it does not supply a general measured-only criterion. A different, measured-only criterion using no wall geometry is in [the spectral index experiment](all-shape-soft-measured-index.md).
