# One Born channel determines its confocal endpoint, and an unknown channel basis changes the inverse

Use the notation of [the delta-wall summation](../../delta-wall-born-cayley-summation.md). Here the focus is the information in positive-order Taylor coefficients when the uncoated modal far amplitude is deliberately withheld. The shape of the fixed outer wall and the one plane wave are known. Adding the uncoated amplitude changes this inverse problem.

## One active confocal channel has an exact circle constraint

Fix the coordinate value \(a\) of the outer ellipsoid and vary the coordinate value \(b<a\) of a confocal soft inner wall. Use the metric-matched positive surface profile giving a unit coordinate-derivative jump. Fix an active separated mode. Let \(O\) be its unit-flux outgoing radial solution, \(J=\Re O\), \(T(c)=J(c)/O(c)\), and \(p(a)>0\) the Sturm flux weight, so \(JO'-J'O=i/p\). The regular solution for the inner obstacle is \(\phi_b=J-T(b)O\). Continuity of the layer at the outer sheet and the inside-minus-outside derivative jump of one give its modal trace
\[
 z=-\frac{O(a)\phi_b(a)}{(JO'-J'O)(a)}=i p(a)O(a)^2[T(a)-T(b)].
\]
The measured Dirichlet endpoint difference in this mode equals \(D_\infty=\beta[T(a)-T(b)]=\kappa z\), with known nonzero incident/far multiplier \(\beta\) and known \(\kappa=\beta/[ip(a)O(a)^2]\). Consequently its change at any strength and all its positive-order Taylor coefficients are
\[
 D(t)=\kappa tz^2/(1+tz),\qquad b_j=(-1)^{j-1}\kappa z^{j+1}\quad (j\ge1).
\]
Since \(T=(1+\bar O/O)/2\), the unknown \(z\) belongs to the exact circle
\[
 \Im z=\frac{|z|^2}{p(a)|O(a)|^2}.
\]
For a constant known metric factor \(\eta>0\) multiplying the sheet strength, both the circle diameter and the trace multiplier acquire the factor \(\eta\). At the unit normalization, **the first complex Born coefficient alone** gives \(z\): take the root of \(b_1/\kappa\) with positive imaginary part, with zero the unique silent case. This recovers the endpoint change and every coupling in the channel. It determines the inner radius locally about a silent root. Larger radius intervals still permit the usual repeated single-mode phases.

For any two physical \(z,w\), writing \(L=p(a)|O(a)|^2\),
\[
 |z^2-w^2|\ge |z-w|(\Im z+\Im w)\ge |z-w|^3/(2L).
\]
The uniform two-point inverse exponent \(1/3\) is optimal even when **all positive-order** coefficients are supplied with the ordinary analytic norm on a fixed complex coupling disk. At an interior silent root \(b_*\), \(T'(b_*)=-i(\bar O/O)(b_*)\arg(O)'(b_*)\ne0\). For \(b=b_*\pm\epsilon\) the two parameters \(z_\pm\) satisfy \(z_++z_-=O(\epsilon^2)\), while \(|z_+-z_-|\asymp\epsilon\). For each fixed \(T\), uniformly on \(|t|\le T\),
\[
 D(t,z_+)-D(t,z_-)=\frac{\kappa t(z_+-z_-)(z_++z_-+tz_+z_-)}{(1+tz_+)(1+tz_-)}=O_T(\epsilon^3).
\]
Relative to the fixed silent datum alone, the exponent is instead \(1/2\). The uncoated amplitude with the known outer endpoint already gives \(\kappa z\) linearly. Neither information is part of the two-point positive-jet lower bound.

On the lower circle semicircle write \(z=x+i[R-\sqrt{R^2-x^2}]\), \(R=L/2\). The single real quadrature \(\Im(b_1/\kappa)=2x[R-\sqrt{R^2-x^2}]\) increases strictly with \(x\), including across zero. Conversely the two circle points \(\pm x+iy\) realized on opposite sides near any interior silent root have equal \(|b_j|\) for **every** \(j\ge1\). This is an exact ambiguity for a phaseless positive-jet bank in that one receiver.

## A real reciprocal four-channel model defeats first-jet recovery

The following is an algebraic countertest to using passivity and reciprocity alone. It is not a construction of distinct scattering obstacles. Normalize the known outer observation to \(Z=I\), the frequency to one, and set \(C=ZA=A\). Fix \(\psi=(1,1,1,1)^T\) (or normalize this vector) and \(h=A\psi\). Define
\[
 A=\operatorname{diag}((x-i)^{-1}:x=0,1,-1,2),\qquad w=(3,-18,-10,25)^T.
\]
This complex symmetric invertible operator satisfies \(\Im A=A^*A\), equivalently \(\Im A^{-1}=-I\). Let \(R\) be the real orthogonal reflection across \(w^\perp\), and \(A'=RAR^T\). The outer observation \(Z\), source preimage \(\psi\) and passivity/reciprocity identities are unchanged. The diagonal of \(A^2\) is \((-1,i/2,-i/2,(3+4i)/25)\), so \(R\psi=\psi\) and \(R A^2\psi=A^2\psi\). The full first Born vector \(-A^2\psi\) agrees exactly. But \(w^T A\psi=6-6i\ne0\), so the endpoints \(-A\psi\) and \(-A'\psi\) differ. Appending one unused coordinate with a common diagonal value and imaginary preimage gives independent real and imaginary source phases, if desired.

For every fixed \(N\) this can still be done with invertible diagonal models. The real functions \(1\), \(\Re(x-i)^{-j},\Im(x-i)^{-j}\) for \(2\le j\le N+1\), and \(\Re(x-i)^{-1}\) are linearly independent: compare the principal parts at the two distinct complex poles \(x=\pm i\). Select finitely many real rational nodes giving full rank by continuity and independence. A real row \(w\) then annihilates all those columns except the last. Reflect as above to match the first \(N\) complete Born vectors exactly while changing the endpoint. The two joint eigenbases differ; the scalar square-root formula assumes the basis is known.

## Actual spherical exterior and one plane wave with a buried nonlocal Robin wall

The nonquantitative construction just given embeds into true Helmholtz scattering in three dimensions with its genuine far-field map, if the wall law may be real symmetric and nonlocal. Fix the frequency, the actual incident direction, a reporting soft sphere of radius \(a\), and the constant sheet weight one. Pick a round degree \(l\) with real angular multiplicity \(2l+1\) at least the finite matrix dimension. On that block the exterior outgoing Dirichlet-to-Neumann map, using the outward radial derivative, equals \((s_l+i\tau_l)I\) with \(\tau_l>0\) by the Hankel Wronskian. The exterior trace-to-far map \(Z\) is also a nonzero scalar times the fixed unit angular identification. The pure soft outer conormal of a plane wave in that degree is a **nonzero complex scalar times a real zonal harmonic** by the partial-wave expansion and Wronskian. A real orthonormal change of basis thus arranges its active coordinates proportionally to the desired fixed real vector \(\psi\), with the unused coordinates zero.

For any of the real symmetric matrices \(X\) with specified real eigenvalues \(x_j\) from the invertible construction above, impose the interior logarithmic derivative matrix \(s_lI+\tau_l X\) at \(a\). To realize it with a strictly buried spherical wall, solve the ordinary real degree-\(l\) radial equation backwards from \(y_j(a)=1,\ y_j'(a)=s_l+\tau_l x_j\). Pick one fixed \(0<b<a\) sufficiently close to \(a\) that all finitely many \(y_j(b)\ne0\). On the inner sphere prescribe a real self-adjoint Robin operator with eigenvalues \(-y_j'(b)/y_j(b)\) in the corresponding real angular eigenvectors and value zero on their orthogonal complement. The boundary condition \(\partial_r u+B_bu=0\) now has exactly the desired outer logarithmic derivative for every input on this subspace. It is an ordinary finite-rank smoothing perturbation of a hard wall with the usual reciprocal, lossless and uniquely outgoing scattering problem. A reflection of the target matrix uses the *same radii* and just reflects this finite operator. All other angular channels have identical wall law for both backgrounds.

The unit single-layer derivative jump at \(a\) says \(A_l=(\Lambda_{\mathrm{in}}-\Lambda_{\mathrm{out}})^{-1}=\tau_l^{-1}(X-iI)^{-1}\) on the controlled block. On it the physical positive-order Taylor columns are the fixed scalar far factor \(Z_l\), times \((-1)^j A_l^{j+1}\psi\): the same gluing proof gives \(h=A\psi_D\), with \(\psi_D\) the physical outer conormal, independently of the interior wall law. Other active angular degrees see no change between the two models. Consequently the full complex angular vectors \(b_1,\ldots,b_N\) of the two models coincide exactly at this one fixed incident wave, although their uncoated full columns differ on the chosen block. Thus their changes required to reach the common outer Dirichlet wall also differ. The absolute outer Dirichlet column itself is fixed since the outer sphere is the same. This realization changes the **buried boundary law**, not its radius, and does not establish ambiguity among ordinary impenetrable sound-soft or sound-hard solids.

## The exact uniform minimax error with finitely many jet vectors

Consider finite-dimensional passive reciprocal operators as above and unit known \(\psi\). The first \(N\) Taylor vectors give \(A^2\psi,\dots,A^{N+1}\psi\), with alternating known signs. Let \(n=N+1\). The Cayley-type unitary \(U=I+2iA\) now follows directly from \(\Im A=A^*A\). Therefore
\[
 \left[A-\frac{(I+2iA)^n}{2in}\right]\psi
\]
uses only the supplied vectors and known \(\psi\): its linear \(A\) term cancels and its constant term is known. It approximates \(A\psi\) with error **exactly** \(1/(2n)\) on every model, since \(\|U^n\psi\|=1\). A reconstruction constrained to have no constant term can instead subtract \((U^n-I)/(2in)\), yielding error at most \(1/n\).

No possibly nonlinear reconstruction improves the exact worst-case constant \(1/(2n)\). The following explicit real signed rule represents \(p'(0)\) for every trigonometric polynomial of degree at most \(n\):
\[
 \theta_l=(2l-1)\pi/(2n),\qquad
 \mu_l=\frac{\sin(n\theta_l)}{4n\sin^2(\theta_l/2)},\qquad l=1,\ldots,2n.
\]
Indeed the cardinal trigonometric polynomials at these nodes are \(L_l(\theta)=\sin(n(\theta-\theta_l))\cot((\theta-\theta_l)/2)/(2n)\), with removable pole at their centers. Their translates have Fourier degree at most \(n\), and \(L_l(\theta_j)=\delta_{lj}\). Every degree-\(n\) trigonometric polynomial differs from its cardinal interpolant only by a multiple of \(\cos(n\theta)\), whose derivative at the origin vanishes. Direct differentiation gives \(L_l'(0)=\mu_l\). Testing \(p=\sin(n\theta)\) gives \(\sum |\mu_l|=n\).

Set \(z(\theta)=(e^{i\theta}-1)/(2i)\). The discrete measure kills the constant and all \(z^j\), \(2\le j\le n\), because those derivatives vanish at \(\theta=0\), while \(\int z\,d\mu=1/2\). All \(2n\) selected diagonal values \(z_l\) are nonzero. At these nodes choose the real unit vectors \(\psi_l=\sqrt{|\mu_l|/n}\), \(w_l=\operatorname{sgn}(\mu_l)\psi_l\). Reflection across \(w^\perp\) now fixes \(\psi,A^2\psi,\ldots,A^n\psi\), whereas the two endpoints differ by \(2|w^T A\psi|=1/n\). The same input to any reconstruction must incur error at least \(1/(2n)\) on one invertible model. This minimax result is for the known identity exterior map; the actual physical exterior trace-to-far operator is generally a smoothing operator distinct from the identity.

**What worked.** Known separation restricts the unknown modal layer to a circle tangent to the real axis, resolving the square-root sign and producing the cubic stability law. In an unknown basis, exact reflections can preserve many positive-order vectors while changing the endpoint. A unitary binomial sum and a trigonometric moment construction give matching upper and lower constants for the resulting approximation error.

**What failed.** Magnitudes of all modal derivatives still lose the side of the silent point. Pure passivity and reciprocity in a matrix model cannot justify one-coefficient inversion for arbitrary inner walls. No finite-dimensional matrix example here establishes physical geometric ambiguity.
