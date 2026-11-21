# Independent check of angular-fiber uniqueness for every planar soft ellipse

Let the true obstacle be a single noncircular planar ellipse with semiaxes \(a>b>0\), focal distance \(f=\sqrt{a^2-b^2}\), and coordinate radius \(\rho_0>0\). One prescribed plane wave at every positive frequency identifies it among all admissible planar sound-soft obstacles with connected exterior. The argument below verifies the modal and physical steps required to use the [angular trace proof](soft-disk-angular-fibers.md).

## Experiment 1. Check that angular growth has exponential type one

Put \(q=k^2 f^2/4\). An orthonormal real basis of the periodic angular Mathieu operator \(L=-\partial_\theta^2+2q\cos(2\theta)\) can be chosen with reflection parity. Label its modes with an index \(n\) repeated twice for \(n>0\), so that \(\lambda_n=n^2+O_q(1)\) by the min–max principle. For \(w=e^{i\theta}\) the incident trace on the true wall is \(g=\exp(Bw+C/w)\), with
\[
 B=\frac{ikf}{4}(e^{\rho_0-i\alpha}+e^{-\rho_0+i\alpha}),\qquad
 C=\frac{ikf}{4}(e^{\rho_0+i\alpha}+e^{-\rho_0-i\alpha}),
\]
where \(d=(\cos\alpha,\sin\alpha)\). Taylor multiplication bounds its ordinary Fourier coefficients by \(C_0^{1+|l|}/|l|!\).

Let \(P_j\) project onto Fourier orders \(|l|\le j\). The angular potential shifts the order by at most two. For all large \(n\), \(1\le h\le n/2\), the eigenfunction equation gives
\[
 \|P_{n-2h}\phi_n\|_2
 \le\frac{2q}{\lambda_n-(n-2h)^2}
                   \|P_{n-2h+2}\phi_n\|_2
 \le \frac{C_1}{nh}\|P_{n-2h+2}\phi_n\|_2 .
\]
After \(s\) steps the bound is \((C_1/n)^s/s!\). For \(l<n\) put \(s=\lfloor(n-l)/2\rfloor\). Multiplying the last bound by the Fourier coefficient for \(|l|\) (here \(l\) denotes its nonnegative order) gives at most \(C_2^{n+1}/n!\), since
\[
  \frac{n!}{l!\,n^s s!}\le n^{s+1}/s!\le ne^n .
\]
For \(l\ge n\) the coefficients of \(g\) alone have a tail bounded by \(C_3^{n+1}/n!\). Summing yields \(|g_n|=|\langle g,\phi_n\rangle|\le C_4^{n+1}/n!\).

For complex angles \(\theta_0\pm it\), \(t\ge0\), propagate the pair \((Y,Y_t/h(t))\), with \(Y=\phi_n(\theta_0\pm it)\), \(h(t)=n+c+ce^t\). Choose \(c\) so \(|\lambda_n-2q\cos[2(\theta_0\pm it)]|\le h(t)^2\). In the sup norm the two-variable first-order system has row norm at most \(h(t)+1\), since \(h'/h\le1\). At \(t=0\) the eigenfunction and its derivative have polynomial sup norms by the equation and one-dimensional Sobolev embedding. Put \(W=\max(|w|,|w|^{-1})\). Gronwall gives
\[
                 |\phi_n(w)|\le C(1+n)^c W^{n+c+1}e^{c W}.
\]
The periodic entire angular function descends to \(\mathbb C^*\). The coefficient of \(n\log W\) here is exactly one, as required when summing against one factorial.

**What worked.** Eigenvalue denominators over the full frequency range give a full factorial, and choosing the derivative normalization to grow linearly with \(e^t\) preserves angular order one. **What would fail.** Retaining a fixed fraction of the Fourier gap gives a fractional factorial. That would admit growth faster than exponential type and would invalidate the uniform cone estimate for the traces.

## Experiment 2. Bound the radial response in a complex far sector

Give the actual exterior problem Dirichlet datum \(\phi_n(\theta)\), and call the outgoing solution \(v_n\). Its physical Neumann trace has \(H^{-1/2}(ds)\) norm polynomial in \(n+1\), by boundedness of the fixed-\(k\) exterior Dirichlet-to-Neumann operator and the polynomial angular Sobolev bounds. The boundary metric is bounded above and below at \(\rho_0\). On the exterior cylinder \(v_n=V_n(\rho)\phi_n(\theta)\), with \(V_n(\rho_0)=1\). For instance, projection onto another angular mode gives an outgoing radial state with homogeneous boundary value. An outgoing radial state decoupled this way is an exterior radiating solution after multiplication by its angular eigenfunction, so it is zero by exterior uniqueness. The differentiated far-field expansion in coordinates verifies the outgoing property of each projected state. In each fixed complex compact set of \(\rho\), the radial ODE
\[
              V_n''=(\lambda_n-2q\cosh 2\rho)V_n
\]
and the initial pair at \(\rho_0\) give \(|V_n|\le C_K e^{C_K n}\) by integration of \((V_n,V_n'/(n+1))\) on straight segments. The derivative at \(\rho_0\) is polynomially bounded by duality against the smooth angular eigenfunction using \(ds=h\,d\theta\) and \(\partial_\rho=h\partial_\nu\). There is no division by an angular or radial special-function value.

Use \(R=(f/2)e^\rho\), \(c_*=f^2/4\), and \(e_\theta=(\cos\theta,\sin\theta)\). In the physical-coordinate representation \(X=R e_\theta+c_*R^{-1}e_{-\theta}\). For real \(\theta\), fixed \(|\arg R|<\pi/4\), and sufficiently large \(|R|\), choose for each real boundary source \(y\) the square root
\[
 \sqrt{(X-y)\cdot(X-y)}=R-e_\theta\cdot y+O(1/R).
\]
The expansion and its required source derivatives are uniform in \(\theta,y\). It is the branch issuing from real positive \(R\). The fixed-order outgoing Hankel asymptotics bound the single and double layer kernels in Green's representation after multiplication by \(R^{1/2}e^{-ikR}\), uniformly in this sector. The same bound holds after differentiation in \(y\) once more, ensuring the \(H^{1/2}(ds)\) test-function norm for the Neumann trace. Projection against \(\phi_n\) over real \(\theta\) gives
\[
        |R^{1/2}e^{-ikR}V_n(\rho)|\le C(1+n)^c .
\]
Indeed the represented projection equals \(V_n\) on the real interval by \(\|\phi_n\|_2=1\) and on the sector by analytic continuation. The Schwarz-reflected incoming amplitude satisfies the reflected bound. [Hankel asymptotics](https://dlmf.nist.gov/10.17.E5)

Thus the separated sum \(U=e^{ikd\cdot X}-\sum_n g_n V_n\phi_n\) is holomorphic on \(\mathbb C_\rho\times\mathbb C_w^*\). On compact \(\rho\)-sets its log-positive growth is bounded by \(C_K(1+W)\). In the far sector its scattered part after multiplication by \(R^{1/2}e^{-ikR}\) has that same exponential type uniformly. The incident wave must be retained explicitly there.

**What worked.** The outgoing physical solution for each unit angular datum provides the far-sector normalization directly. **What would fail.** Pointwise geometric estimates on the layer kernel at complex angular \(\theta\) need not hold. Only real angles enter the radial projection. Complex angular growth is recovered in the separated sum afterwards.

## Experiment 3. Check the proper angular parameter and the forward direction

Take the Schwarz reflection \(U^\#(\rho,w)=\overline{U(\bar\rho,1/\bar w)}\). Both equations vanish on a physical zero since real angles satisfy \(|w|=1\). Put
\[
       v=(e^{-i\alpha}w+e^{i\alpha}/w)/2-1,\qquad
       j=(e^{i\alpha}w+e^{-i\alpha}/w)/2 .
\]
Projection \((\rho,w)\mapsto(\rho,v)\) is finite and proper of degree two, and \(|j|+W\le C(1+|v|)\). Define \(H=e^{-ikR}U\). Its symmetric product \(P=H(\rho,w)H(\rho,e^{2i\alpha}/w)\) is entire on the \((\rho,v)\) plane, also across the two ramification values by the elementary symmetric local-power-series expansion. A one-dimensional nonconstant-\(\rho\) common-zero component projects to a closed irreducible analytic curve \(C\) in \(P=0\), by properness. Every projected point has a lift giving both equations.

At \(v=0\) the unique \(w=e^{i\alpha}\) gives \(H=\exp(ik c_*\cos(2\alpha)/R)+O(|R|^{-1/2})\). Thus \(P(\rho,0)\) is bounded away from zero on a far log strip. Its global zeros are a discrete subset of the \(\rho\)-plane. At a common lift the two equations imply
\[
 e^{|\Im(k[R v+c_*j/R])|}\le C|R|^{-1/2} e^{C(1+|v|)} .
\]
It follows that \(|v|\ge c\log|R|-C\) and \(|\Im(kRv)|/|kRv|\le C/|R|\) at every projected point over a sufficiently far strip. The symmetric product's type is still one, and on this strip its Jensen bound for fibers counted within \(|v|\le T,\ T\ge1\), is \(O(|R|T)\). Both lifts contribute the same incident phase \(kRv\) and corrections bounded by \(C(1+|v|)/|R|\).

The angular-fiber proof now applies to the closed projected curve \(C\), using the entire local normalized divisor \(P(\rho,v)/P(\rho,0)\) away from those discrete base points. The moments \(\sum_C v^{-q}\), \(q\ge2\), are holomorphic there by the rescaled-divisor area bound in the [trace lemma](sphere-complex-trace.md). On the far strip the reciprocal-square phase sum \(\sum_C(kRv)^{-2}\) lies in a cone with angular half-width \(O(|R|^{-1})\) about the positive real axis and its modulus is \(O(1/(|R|\log|R|))\). If nonzero its argument is harmonic of size \(O(e^{-\Re\rho})\). The harmonic interior gradient estimate and Cauchy–Riemann bound \(|\partial_x\log|\sum_C(kRv)^{-2}||\le C e^{-x}\) on the real line, contradicting convergence to zero. The fibers are empty throughout that strip. All even moments then vanish throughout the connected complement of the discrete set. The meromorphic generating function \(\sum_C(v^2-z)^{-1}\) has negative-integer residues at its poles. Its zero Taylor series forces the absence of every fiber point there. A nonconstant projection cannot map into the remaining discrete set. Therefore all common curves have constant \(\rho\).

**What worked.** The finite angular quotient deals simultaneously with the two punctures \(w=0,\infty\). The forward correction is uniformly small at the normalization point and grows only linearly in \(|v|\) elsewhere. **What would fail.** Replacing the common curve by the entire common zero set of two separately symmetric products could pair an outgoing zero on one angular lift with an incoming zero on the other. The proof projects an actual common component.

## Experiment 4. Recover the real wall and exclude other radii

There are infinitely many \(g_n\ne0\). Otherwise a nonzero polynomial in \(L\) would annihilate \(g\). For each integer \(h\ge1\), \(g^{-1}L^h g\) is a Laurent polynomial with highest coefficient \((B^2+q)^h\) at degree \(2h\). Here \(B^2+q\ne0\), since its vanishing would give \(e^{\rho_0-i\alpha}+e^{-\rho_0+i\alpha}=\pm2\), requiring \(e^{\rho_0-i\alpha}=\pm1\) and contradicting \(\rho_0>0\). The highest degree in the purported polynomial relation is impossible.

For each \(g_n\ne0\), the corresponding radial incident mode \(I_n\) has \(\Im(\bar I_n I_n')=0\). Indeed \(X(-\rho,-\theta)=X(\rho,\theta)\), so its projection is even or odd in \(\rho\) according to angular reflection parity. Its flux is zero at zero and conserved by the real radial equation. A nonzero outgoing radial state has strictly positive flux: integration over a large ellipse gives the usual exterior outgoing far-field flux \(k\|v_\infty\|_2^2>0\), with \(ds\,\partial_\nu=d\theta\,\partial_\rho\); Rellich rules out a vanishing far field of a nonzero outgoing state. Consequently \(I_n-g_n V_n\) is nonzero for every such \(n\). If a second real vertical common line at \(\rho_*\ne\rho_0\) existed, integrating the radial ODE between those two radii against the conjugate of this total mode would give
\[
 0=\int_{\min(\rho_*,\rho_0)}^{\max(\rho_*,\rho_0)}
       \bigl(|u_n'|^2+[\lambda_n-2q\cosh(2\rho)]|u_n|^2\bigr)\,d\rho .
\]
The continuous potential is bounded on this fixed compact interval. Select an excited \(n\) with sufficiently large \(\lambda_n\) to get a contradiction. This includes \(\rho_*=0\) and \(\rho_*=-\rho_0\).

For any equal-data rival and any boundary point away from the two foci, choose a path in the connected rival exterior from the common far region to a small exterior collar of that point, avoiding the two foci. Lift the path by the regular double covering \(z=f\cosh(\rho+i\theta)\). Local continuation identifies the rival field with that particular lift of \(U\) up to the collar and one-sided continuity gives common zeros along the boundary arc. In the common complex zero set all curve germs through any point have the same constant \(\rho\) as that point, and isolated zeros are locally isolated. Local finiteness of the irreducible germs now makes the arc lie on a genuine real vertical line, which must be \(\rho_0\). Thus the whole wall away from the foci lies on the physical true ellipse. Closedness and density give this containment at every point, thereby excluding walls through a focus as well. Each connected compact smooth wall component contained in the ellipse equals that full ellipse. Connected exterior and one-sided boundary regularity recover its filled interior.

**What worked.** The parity flux argument needs infinitely many excited modes only along a subsequence and avoids generic incidence hypotheses. A separate path per boundary chart suffices even with multiple obstacle components or focal points on the rival closure. **Scope.** The true shape may have arbitrary eccentricity, scale, center and orientation. The argument relies on separation in elliptic coordinates on the true obstacle and the sound-soft boundary condition.
