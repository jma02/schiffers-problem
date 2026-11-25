# What boundary winding can exclude in a Dirichlet shell

Suppose two nested planar sound-soft Jordan obstacles with disjoint \(C^2\) boundaries give the same full far field for a prescribed plane wave and wavenumber \(k\). Let \(A\) be the annulus between the walls. The smaller obstacle's total field \(u\) vanishes on both walls, including the outer one by exterior continuation. Both real components are independent Dirichlet eigenfunctions at \(k^2\) in \(A\). A real relation would continue to the full exterior, contradicted on the incident ray at infinity.

## 1. Count nodal domains from the normal trace

Assume the complex normal derivative \(q_j=\partial_\nu u\) never vanishes on either wall. Orient each wall counterclockwise and let \(w_j=\deg(q_j/|q_j|)\). Either choice of unit normal gives the same winding. Set \(s=\max(2,|w_1|+|w_2|)\). Then
\[
  \lambda_{s+1}^{D}(A)\le k^2,\qquad
  |A|\ge s\,\pi j_{0,1}^2/k^2.
\]
Thus either the spectral or the area bound can exclude a pair of nested star-shaped candidates. The trace of each proposed physical field can be used on its own wall.

Here is the nodal count. Take \(v=\Re(e^{-i\alpha}u)\), which is nonzero for every \(\alpha\). At least \(2|w_j|\) zeros of \(\partial_\nu v\) with sign change occur around wall \(j\). Indeed a lifted argument of \(q_j\) changes by \(2\pi w_j\) in one turn. Choose the start of the parametrization and phase to avoid a projected zero at the start. Each intermediate level \(\pi/2+\pi l\) relative to the phase requires a crossing. The boundary zeros are isolated. In a boundary chart, the one-sided leading expansion of a real Dirichlet field at a zero of order \(m\) has term \(c\Im z^m\) when the real axis is the tangent, together with the differentiated expansion. On the curve \(\partial_\nu v\) therefore has leading term \(\pm cm t^{m-1}\) along arclength \(t\). The expansion follows by flattening conformally and reflecting the equation with bounded potential, as in [the planar contact proof](hard.md). It also yields \(m-1\) interior nodal rays locally. To see the count, in flattened coordinates on each small semicircle the signs away from the rays of \(\Im z^m\) are fixed. Near each interior ray, the uniform angular-derivative expansion is nonzero, so exactly one nodal point occurs there and its locally smooth branch extends radially. The odd reflection gives the two boundary rays themselves. Interior critical zeros have the corresponding full-disk harmonic expansions. It follows by compactness that the nodal arcs form a finite graph after adjoining the boundary circles. Regular interior points have a single smooth local nodal arc, which also precludes accumulation of distinct closed components.

Collapse each boundary circle to a separate vertex. The resulting sphere contains the nodal graph, whose two boundary vertices have total valence \(b\ge2(|w_1|+|w_2|)\). Include a boundary vertex even when it is isolated. Insert an auxiliary degree-two vertex on each closed nodal loop. Every interior vertex has degree \(2m\ge2\). Euler's formula for a graph on a sphere with \(c\ge1\) connected components gives
\[
  \#\{\text{nodal domains}\}=1+c+E-V
  =\tfrac12 b+c-1+\sum_{\rm int}(m-1)\ \ge\ |w_1|+|w_2|.
\]
Each face is a nodal domain because away from the collapsed vertices the quotient is the open annulus. There are at least two domains independently by orthogonality to the positive ground state. Each nodal domain contributes at least \(\pi j_{0,1}^2/k^2\) area by Faber–Krahn. For the spectral bound, extend \(v\) from each nodal domain by zero. These disjoint functions belong to \(H^1_0(A)\) and have quadratic form \(\int(|\nabla f|^2-k^2 f^2)=0\), including by truncation if necessary. Adjoin the independent eigenfunction \(\Im(e^{-i\alpha}u)\). It cannot coincide with a combination of the pieces, by continuation from any open sign domain, and its cross form with each piece is zero by its weak equation. Min–max proves the displayed eigenvalue bound.

**What worked.** The integers for the two boundary traces enter additively. On a concentric annulus with a first radial mode \(R_m(r)e^{im\theta}\), a real projection has precisely \(2m\) angular sign domains, realizing the winding count exactly.

**Where it stops.** The index can vanish. No positive lower bound on the winding of a plane-wave normal derivative follows from this graph argument. A zero of the normal trace also prevents using its degree without additional local analysis.

## 2. An exact shell with zero winding and twelve vortices

On \(a<r<1\) put \(\lambda_{n,l}(a)\) for the \(l\)-th radial Dirichlet eigenvalue in angular momentum \(n\). Some \(1/16<a<3/4\) satisfies \(\lambda_{0,2}(a)=\lambda_{6,1}(a)\). Indeed the substitution \(R(r)=g(r)/\sqrt r\) gives the ordinary interval operator
\[
   -g''+(n^2-1/4)g/r^2 .
\]
At \(a=1/16\), \(\lambda_{0,2}\le4\pi^2/(1-a)^2<\pi^2/(1-a)^2+36-1/4\le\lambda_{6,1}\). At \(a=3/4\) the difference in the other direction is bounded below by \(3\pi^2/(1-a)^2-36/a^2>0\). Continuity follows by rescaling to a fixed interval and applying min–max to continuously varying regular coefficients. Bisection on the Bessel determinants gives \(a\simeq0.3709413999227\) and \(\sqrt\lambda\simeq9.95600840849\). Existence follows from the two rigorous comparisons, independently of those decimals. Dilation realizes any prescribed wavenumber.

At this crossing take real radial eigenfunctions and set
\[
 U=R_{0,2}(r)+iR_{6,1}(r)\cos(6\theta).
\]
On each wall the real normal derivative is a nonzero constant, by uniqueness for the radial ODE. Both complex normal derivatives are everywhere nonzero and have winding zero. The real part has one simple interior radial zero, and \(R_{6,1}\) is strictly positive in the annulus. The twelve intersections of that zero circle with \(\cos(6\theta)=0\) are simple vortices of \(U\). Their local indices alternate \(+1,-1\). Their sum, equal to outer minus inner trace winding, vanishes. For this degree identity use collars just inside the walls where \(U\) is a nonvanishing scalar normal displacement times \(q_j+o(1)\), remove small circles around the vortices, and add the boundary phase increments.

There is a physical scattering interpretation. Each real radial solution is \(A_nJ_n+B_nY_n=(A_n+iB_n)J_n-iB_n H_n^{(1)}\), with real \(A_n,B_n\). The finite sum of regular angular modes is an entire Herglotz incident wave with smooth density, by Jacobi–Anger. The remaining finite sum is outgoing. Either disk has exactly this same incident field and exterior outgoing field. Smooth Herglotz illumination is a different experiment from the prescribed single plane wave.

**What worked.** This example tests three proposed invariants simultaneously. A genuine nested shell can have nonzero normal derivatives, both boundary windings zero, and total interior vortex index zero.

**Where it stops.** A finite smooth angular density cannot equal a directional point mass. An argument separating the two nested disks for one plane wave must use a further fact about the incoming field.

## 3. What a mirror symmetry fixing the incidence contributes

Suppose both planar soft obstacles are invariant under reflection in a common line parallel to the incident direction. Their total fields are even after using coordinates centered on the line. If they differ, a Dirichlet discrepancy component carries the two independent real fields. If reflection exchanges that component with another, include both and extend by zero; if it fixes the component, extend the two fields directly. They belong to the even Dirichlet space of any symmetric common container that contains the discrepancies. In that same space there is a strictly lower eigenmode on the discrepancy: take the positive ground state of the component, adding its reflected copy if necessary. The positive ground state on an invariant connected component is even by simplicity. Extending it by zero and using min–max on the span of the three functions gives \(\lambda_3^{\mathrm{even}}(\Omega)\le k^2\). The negative and zero modes are orthogonal in the discrepancy by self-adjointness.

In a common disk of radius \(R\) centered on this line, \(\lambda_3^{\mathrm{even}}=j_{2,1}^2/R^2\). Only the cosine angular mode survives for each positive angular index, and \(j_{2,1}<j_{0,2}\) by Bessel recurrence and the sign at the second simple zero of \(J_0\). Thus one wave distinguishes these symmetric candidates when \(kR<5.135622\ldots\). If the pair is nested and the outer shape is a disk, only the field and the discrepancy following from that nesting are needed for this argument. In three dimensions a common body-of-revolution hypothesis about the incidence axis yields the corresponding zonal bound \(kR<j_{5/2,1}=5.763459\ldots\) in a centered ball. The connected rotation group preserves each discrepancy component and its positive ground state.

**What worked.** A symmetry that fixes the incident direction restricts the allowed eigenfunctions, even though it generates no additional experiments. The gain comes from removing the repeated angular sine modes or the nonzonal spherical harmonics from the counting space.

**Where it stops.** In the planar statement the symmetry of both candidates must be justified independently. A single reflection need not fix every member of a finite candidate family.

## 4. A single incident plane wave with boundary winding \(-1\)

The physical incident field itself does not force zero boundary winding. Consider the actual sound-soft scattering problem at \(k=6\) with \(d=(21,20)/29\) and the strictly star-shaped analytic obstacle
\[
z(t)=e^{it}(1+(7/20)\cos 3t),\qquad 0\le t\le2\pi .
\]
Its exact complex normal derivative is nowhere zero and winds **minus once** counterclockwise. The [reproducible certificate](winding_certificate.py) uses NumPy binary64, the [validated Bessel kernels](winding_bessel.py), and an explicit [Dirichlet residual to normal error estimate](winding-error.md). Ordinary library Bessel functions appear only in a least-squares initializer. Any generated finite set of source coefficients passing the independent checks suffices.

**Consequences.** At a large circle the total field is the incident wave plus a uniformly small outgoing term, hence has degree zero. On a sufficiently close exterior collar it has the wall derivative's degree by Taylor expansion in normal displacement. The degree difference is \(+1\); in particular the actual exterior field has a zero. This describes total topological degree and does not presume all the zeros are isolated. Also, at the *same* shape and frequency there exists an incident angle with a simultaneous boundary critical zero \(u=\partial_\nu u=0\). Start incidence along the positive horizontal symmetry axis. Reflection then makes the normal trace retrace itself and have degree zero if it never vanishes. Continuously turn the direction to the one above. Either the starting trace already vanishes or the degree change forces a zero during this motion. The required continuity in the uniform norm follows from the normal-error estimate applied to the difference of the scattered fields, whose Dirichlet trace is the difference of incident waves on the fixed wall. Dilation and rotation transfer both examples to a prescribed positive wavenumber and direction, by choosing the shape correspondingly. These are counterexamples to universal assumptions about winding, absence of exterior zeros, and the nonvanishing of wall gradients.

### Continuous certificate from the finite arrays

Identify the plane with the complex plane. The trial field is
\[
   v(p)=e^{6i p\cdot d}+\sum_{\ell=1}^{200} c_\ell H_0^{(1)}(6|p-a_\ell|).
\]
The source coordinates and coefficients output by the initializer are exact dyadic parameters for the trial function. The certificate verifies directly that every source is inside the wall by the polar inequality using \(\cos(3\arg a)=\Re(a^3)/|a|^3\). The field is therefore a legitimate outgoing perturbation of the prescribed incident wave in the whole physical exterior. Write \(f(t)=v(z(t))\), \(N(t)=-i z'(t)\) (a real planar normal vector in the complex-plane identification), and \(Q(t)=N(t)\cdot\nabla v(z(t))\). The code encloses \(f,f',f''\) and \(Q\) on a uniform grid of \(M=16384\) samples. For example, for \(r=|z-a|\), \(r'=((z-a)\cdot z')/r,\ r''=(|z'|^2+(z-a)\cdot z''-(r')^2)/r\), the second derivative of the Hankel trace is
\[
  \big(6H_1^{(1)}(6r)/r-36H_0^{(1)}(6r)\big)(r')^2
                  -6H_1^{(1)}(6r)r''.
\]
Grid trigonometry uses a Taylor series on the argument divided by 32 and five complex squarings with interval arithmetic. Endpoint operations round outwards; row summations include the usual \(\gamma_n\) absolute summation-error allowance. The [kernel calculation](winding-error.md) specifies the series, remainders, coefficient conversions, and assumptions on binary64 arithmetic.

For control between samples set \(\sigma=1/32\). Both \(f,Q\) extend holomorphically to \(|\Im t|\le\sigma\), and each has modulus below \(10^{21}\) there. The following details also give a direct route to checking that intentionally loose bound.

* Put \(Z(t)=e^{it}+(7/40)(e^{4it}+e^{-2it})\) and \(\widetilde Z(t)=Z(-t)\). On the strip \(|Z|,|\widetilde Z|<1.43\) and their first derivative moduli are at most \(e^\sigma+0.7e^{4\sigma}+0.35 e^{2\sigma}<2.21\). On the real line \(|z'|\le2.05\). The verified source separations at the grid nodes exceed \(0.112\), so every real separation exceeds \(0.11\) after subtracting \(2.05\pi/M\).
* The holomorphic radial argument is \(6\sqrt{(Z-a)(\widetilde Z-\bar a)}\). Each factor changes by at most \(2.21\sigma<0.070\) when moving vertically from the real line. Each factor divided by its starting value is in the disk centered at 1 of radius \(0.070/0.11\). The product's argument therefore stays strictly between \(-\pi,\pi\), and the principal square root continues the positive distance on the real line. Its modulus lies between \(0.04\) and \(3.43\), using the verified \(|a|<2\). Thus the Hankel argument has modulus between \(0.24\) and 21 and argument of magnitude less than \(\pi/2\).
* On this complex-argument region \(|H_0^{(1)}|,|H_1^{(1)}|<10^{13}\). For an explicit bound put \(s=|\zeta|\). The series for \(J_0\) is absolutely bounded by \(e^s\) since \(1/(4^m(m!)^2)\le1/(2m)!\); its first derivative is bounded by the same exponential. In the series \(\pi Y_0/2=(\log(\zeta/2)+\gamma)J_0+S\), the \(m\)-th coefficient of the regular series \(S\) has the same unsigned factor times the harmonic number \(h_m\le 2m\). Hence \(|S|\le s e^s\) and \(|S'|\le(s+1)e^s\), by summing \(j^2s^{j-1}/j!\) for \(j=2m\) and majorizing by all integers. Use \(|\log(\zeta/2)+\gamma|<6\), \(Y_1=-Y'_0\) and \(s>0.24\).
* The analytically continued Cartesian coordinates are \((Z+\widetilde Z)/2\) and \((Z-\widetilde Z)/(2i)\). Each has modulus at most 1.43, and the continued normal components have modulus at most 2.21. Each normal derivative of the radial function introduces a factor at most \(6(2)(2.21)(3.43)/0.04<2300\) times the first Hankel function of order one. With \(\sum_\ell|c_\ell|<10^4\) checked by the code, and the incident terms bounded immediately using \(|d|=1\), this proves both strip bounds.

Let \(P\) denote angular Fourier truncation at degree \(n=3072\) of either \(f\) or \(Q\). Their coefficient magnitudes are at most \(10^{21}e^{-\sigma |l|}\) by contour shift. For \(j=0,1,2\) the sup error after \(j\) derivatives is less than \(\epsilon=10^{-9}\). Indeed the bound on the two tails is at most
\[
   \frac{2\cdot10^{21}(n+1)^2 e^{-(n+1)\sigma}}
        {1-e^{-\sigma}(1+1/(n+1))^2}<10^{-9}.
\]
Bernstein's inequality \(\|P'\|_\infty\le n\|P\|_\infty\) gives \(\|P\|_\infty\le\max_{\rm grid}|P|/(1-\pi n/M)\) by moving only to the nearest grid point. Apply this to the truncations of each \(f^{(j)}\). The actual run gave uniform upper bounds \(F_0<3.55\cdot10^{-9}\), \(F_1<4.27\cdot10^{-9}\), \(F_2<2.04\cdot10^{-8}\). The pointwise PDE estimate for the unnormalized normal trace has error at most \(2.06(15000F_0+3600F_1+3.1F_2)<0.000142\) on the entire wall.

It remains to control \(Q(t)\) between the verified grid values. Let \(\Delta_2\) bound the maximum grid second-difference modulus of \(Q\) (no division by the grid spacing \(h=2\pi/M\)). For its truncation \(P\), Taylor's theorem gives \(|h^2P''(t)-(P(t+h)-2P(t)+P(t-h))|\le h^4\|P^{(4)}\|_\infty/12\) on the grid. Use Bernstein twice to bound the fourth derivative by \(n^2\|P''\|_\infty\), and the nearest-grid inequality above for \(P''\). The distance between \(Q(t)\) and the linearly interpolated exact endpoint values on any grid interval is at most
\[
   2\epsilon+\frac{\Delta_2+4\epsilon}{8(1-\pi n/M-h^2n^2/12)}
   <0.000099 .
\]
Here the interpolation bound for \(P\) is \(h^2\|P''\|_\infty/8\). On every interval the verified endpoint rectangles for \(Q\) lie in a common coordinate half-plane with separating margin greater than 0.01159, over forty times the combined error. Thus the true unnormalized normal trace on each entire interval and the chord between the numerical endpoint midpoints are in the same open half-plane. Straight-line homotopy preserves degree. Counting upward minus downward positive-real-ray crossings of the midpoint polygon gives \(-1\); a crossing of the horizontal axis can occur only on an edge whose endpoints have strictly positive real parts or strictly negative real parts by the half-plane test. Normalizing by the positive wall speed \(|z'|\) preserves the winding.

**What worked.** The residual, derivative error and winding are enclosed on the whole smooth boundary of one physical obstacle. The verified nonzero winding uses one incident plane wave at fixed frequency. Reflection then forces a simultaneous critical zero for another incident direction without needing to solve for the critical point numerically.

**Where it stops.** A boundary winding obstructs some discrepancy spectra by Experiment 1 and forces singular total phase in this exterior. It gives no second Dirichlet wall of the same plane-wave field. In a separate mesh check on ellipses, high numerical winding often disappeared on refinement, which motivated certification of both residual derivatives and the continuous curve.
