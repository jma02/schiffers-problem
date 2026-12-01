# Two tests above a simple third eigenvalue for the prescribed traveling plane

Let \(B\) be the connected interior of one isolated bounded \(C^2\) sound-soft solid with connected exterior in dimension \(n\ge2\). Assume
\[
             \lambda_2(B)<\mu=\lambda_3(B)<\lambda_4(B),\qquad k_0=\sqrt\mu.
\]
The competitors considered here are all nonempty smooth strictly buried solids \(K\Subset B\) with connected exterior, permitting arbitrarily many components. At and below \(\mu\) the ordinary strict comparison already precludes a match. The issue is a sequence of these matches with \((k_j,d_j)\to(k_0,d)\) from above. Nodal counts for an unconstrained chamber cannot give a gap here, because every third eigenfunction changes sign. [Packing threshold](85-chamber-packing.md)

We use two prior physical facts about this sequence. One real quadrature \(f=\Re(\alpha U_B)\), \(|\alpha|=1\), at the limiting plane must extend as a real entire Helmholtz field. On \(B\) it is the third eigenfunction with its physical normalization. In the full space it has one nontrivial standing incident wave in direction \(d\) plus a real \(L^1\)-density Herglotz field. At each \(k_0\) at most one oriented \(d\) can have such a quadrature at this isolated host. Furthermore, if \(f\) has three nodal domains in \(B\), the two domains of the repeated sign cannot both meet regular outer-wall patches. If it has two, the other physical quadrature along any matching sequence stays bounded in \(H^1(B)\) after zero extension, solves free Helmholtz in the limit in each nodal domain, and has the measured continuation through every regular outer patch. A regular patch here has \(\partial_\nu f\ne0\). [Measured eigenspace restriction](../inner-collar-mode-test-for-a-hidden-filling.md) · [Unique deficient direction](../unique-deficient-direction.md) · [Two- and three-domain compactness](../two-and-three-nodal-domains-at-the-exceptional-direction.md)

## A sign-reversing local isometry removes the exceptional direction

Let \(\phi\) be a real third eigenfunction of the **filled** \(B\). Suppose an involutive Euclidean isometry \(S\) and a nonempty open set \(P\subset B\cap S(B)\) satisfy
\[
                         \phi(Sx)=-\phi(x)\qquad(x\in P).              \tag{1}
\]
There is \(\epsilon_B>0\) such that every individual incident direction excludes every nonempty strictly buried match for \(0<k^2\le\mu+\epsilon_B\). In particular any relatively open flat hypersurface patch in the *interior nodal set* of \(\phi\) suffices. Select reflection in its plane. The two solutions \(\phi\) and \(-\phi\circ S\) have identical zero trace and identical normal derivative there, so they coincide in a small two-sided ball. This is a test on the internal eigenfunction. The host is not assumed invariant under the isometry.

To prove the criterion, suppose a sequence exists. Since the filled eigenvalue is simple, its entire physical quadrature \(f\) satisfies (1), and analyticity extends \(f\circ S=-f\) to the whole space. Write \(Sx=c+Q(x-c)\) about a fixed point (every Euclidean involution has one). The two atoms of \(f\) have nonzero coefficients at \(d,-d\). Uniqueness of the angular Fourier measure and the diffuse nature of the remainder force \(Qd=\pm d\). If \(Qd=d\), the affine map fixes \(d\cdot x\) exactly, so the standing wave cannot change sign. Hence \(Qd=-d\).

The two or three nodal domains of \(f|_B\) are full-space sign domains, since \(f=0\) on all of \(\partial B\). A point of \(P\) with \(f\ne0\) and its image belong to a pair \(C_+,C_-\) of opposite-sign domains interchanged globally by \(S\). If there are only two, their closed union is \(\bar B\). Then \(S(B)=B\). Reflecting the physical problem transports the deficient direction \(d\) to the distinct direction \(-d\), including the constant phase factor from the translation. This contradicts uniqueness of the deficient direction.

If there is a third domain \(A\), rename signs so \(A,C_+\) have the same sign. The full-space domain \(S(A)\) is different from \(C_-\) and lies in the exterior of \(\bar B\): otherwise it would be one of the three domains already in \(B\), and the involution already interchanges \(C_+,C_-\). We show that **both** \(A,C_+\) meet regular outer-wall patches.

* If \(A\) had no such patch, every regular point of \(\partial A\) would be inside \(B\), with the opposite side in \(C_-\), the only opposite-sign domain there. Indeed at a regular point of \(\partial B\) the full nodal hypersurface and the native wall agree locally by the implicit function theorem. Thus every regular point of \(\partial S(A)\) would belong to \(\overline{S(C_-)}=\overline{C_+}\subset\bar B\). Yet \(S(A)\) is bounded and a point of it can escape to infinity in the open connected exterior of \(\bar B\), avoiding the singular nodal set. Its first exit from \(S(A)\) would be a regular boundary point outside \(\bar B\).
* If \(C_+\) had no regular outer patch, every regular point of its boundary would have \(C_-\) on its opposite side by the same reasoning. Applying \(S\), every regular point of \(\partial C_-\) would have \(C_+\) on its opposite side. Inside \(B\) connect a point of \(A\) to one of \(C_-\) by a path avoiding the singular nodal set. Its first exit from \(A\) is a regular interface with \(C_-\), contradicting the preceding adjacency.

The paths exist because the singular set of a nonzero analytic Helmholtz field is locally stratified in codimension at least two. On a compact portion of a connected open set a path can be perturbed there to avoid those strata. The two same-sign visible domains contradict the three-cell compactness result. These are all Courant possibilities. Compactness of the incident sphere makes the exclusion interval uniform in direction. The overlap \(P\) in (1) is important: sign symmetry alone somewhere in space need not pair two domains *inside this host*.

## A radiation source on the known internal nodal interface

For a second test, allow an arbitrary \(B\) and work at its possible deficient direction. Assume the extended phase \(f\) has two nodal domains in \(B\), and set
\[
                      Z=\overline{\{x\in B:f(x)=0\}}.
\]
The closure is in physical space. Thus \(Z\) includes endpoints of the interior interface but excludes every regular outer-wall patch. Let \(F_B(e)\) be the measured **scattered** far field for the prescribed unit plane. Write \(\gamma_{n,k_0}\ne0\) for the outgoing fundamental solution's far coefficient in the same convention, with \(L=-\Delta-\mu\). Any accumulating sequence requires a real compactly supported distribution \(\sigma\in H^{-1}(\mathbb R^n)\) with
\[
      \operatorname{supp}\sigma\subset Z,\qquad
      \widehat{\sigma}(k_0 e)=\frac{\alpha F_B(e)}{i\gamma_{n,k_0}}
                   \quad(e\in S^{n-1}),                                \tag{2}
\]
where \(\widehat\sigma(\zeta)=\langle\sigma,e^{-i\zeta\cdot x}\rangle\). If both cells meet regular outer-wall patches this source is unique. With one hidden cell \(C_h\), any two real representatives differ by a real multiple of \(L(f\mathbf1_{C_h})\). Failure of (2) excludes a buried match in a full neighborhood of \((k_0,d)\). This tests the angular data directly against the interface of the filled eigenfunction.

In fact glue the weak \(H^1_0(B)\) limit \(b\) of the second physical phase to \(\Im(\alpha U_B)\) outside. The resulting \(b_{\rm all}\in H^1_{\rm loc}(\mathbb R^n)\) is free in both cells, in the exterior, and across each regular outer patch by the fixed continuation strips. An outer-wall point outside \(Z\) is regular: in its one-sided graph box \(f\) has fixed strict sign on the interior side of the filled wall, so the interior sphere condition and the Hopf lemma give nonzero conormal. Hence \(\sigma=Lb_{\rm all}\) is in \(H^{-1}\) and supported on \(Z\). The global field \(f+i b_{\rm all}-\alpha e^{ik_0 d\cdot x}\) is outgoing with source \(i\sigma\), so its far field gives (2).

Conversely, for the kernel assertion take a source on \(Z\) with zero pattern. Its outgoing potential lies in \(H^1_{\rm loc}\) and is zero throughout the unbounded component of \(\mathbb R^n\setminus Z\) by Rellich. Each visible cell belongs to that component, since one can cross a regular outer patch. The only remaining possible component is the hidden cell. If it occurs, the potential belongs to \(H^1_0(C_h)\) upon restriction there. Indeed it vanishes on the opposite side of every regular interior interface, has zero outer trace, and the singular nodal set is locally of zero \(H^1\)-capacity. Since \(f|_{C_h}\) is a one-sign ground state at \(\mu\), the kernel consists precisely of the indicated multiples. With both cells visible the potential vanishes almost everywhere in space, hence so does the source. This kernel computation also applies to complex sources after complexification. [Zero-trace argument at a hidden cell](../two-and-three-nodal-domains-at-the-exceptional-direction.md)

Here are two tests of (2) which do not require continuing the companion into the cells. Choose a ball \(Q\) containing \(\bar B\) in its interior and a smooth compactly supported cutoff \(\chi=1\) near \(\bar B\). Take \(\chi\) supported in \(Q\). For a smooth complex angular weight \(a\), write \(P_a(x)=\int a(e)e^{-ik_0 e\cdot x}\,de\) and let \(\mathfrak t_Z(P_a)\) be the quotient norm of \(\chi P_a\) in \(H^1_0(Q)/H^1_0(Q\setminus Z)\), with the latter subspace extended by zero. Then (2) is equivalent to the finite boundedness condition
\[
 \left|\int_{S^{n-1}} a(e)\,\frac{\alpha F_B(e)}{i\gamma_{n,k_0}}\,de\right|
                            \le C\,\mathfrak t_Z(P_a)
                              \quad\text{for all }a.                     \tag{3}
\]
Necessity is duality. A bounded functional on these probe classes extends to the whole quotient and gives an \(H^{-1}\) source supported on \(Z\) by multiplication with a cutoff equal to one near \(Z\). At the deficient direction the normalized data in (2) are Hermitian under \(e\mapsto-e\), since the real quadrature is entire. Explicitly the imaginary quadrature of the zero-filled native total, joined to a real continuation of the first phase, provides a real representative on the *full* outer wall. Thus the real part of any complex representative in (3) still represents the prescribed pattern. A single zero-trace probe with nonzero pairing, or a sequence with unit pairing and quotient norms tending to zero, rejects the rival sequence.

There is also a growth obstruction. Analytically extend the normalized pattern to the complex quadric \(\zeta\cdot\zeta=\mu\) from its values at \(k_0e\), and denote it by \(\mathcal F(\zeta)\). Write \(h_Z(v)=\sup_{x\in Z}v\cdot x\) and \(Z_r=\{x:\operatorname{dist}(x,Z)<r\}\). As \(|\zeta|\to\infty\) on the quadric, (2) forces, with \(M=1+|\zeta|\),
\[
              |\mathcal F(\zeta)|\,e^{-h_Z(\Im\zeta)}
                               =o\!\left(M\,|Z_{3/M}|^{1/2}\right).       \tag{4}
\]
To verify (4), represent \(\sigma=f_0+\operatorname{div}f_1\) using an \(L^2\) scalar and vector. In the evaluation of its transform multiply the exponential by a smooth cutoff equal to one on \(Z_{1/M}\), supported in \(Z_{3/M}\), of gradient at most \(CM\). Such cutoffs follow by smoothing the corresponding distance cutoff. Both the cutoff and differentiated product have absolute values bounded by \(CM\exp(h_Z(\Im\zeta)+3)\) there. Their integrals against \(f_0,f_1\) satisfy the asserted estimate by Cauchy–Schwarz, since those \(L^2\) norms on the shrinking neighborhood tend to zero and \(Z\) has zero volume. The transform equals the complex continuation by uniqueness from the real sphere. In particular a measured exponential type greater than the support height of this *internal* interface in any direction rules out accumulation.

## The forward amplitude pays for the capacity of the source support

Write \(S^+\sigma=\Phi^+_{k_0}*\sigma\). There is a further necessary condition independent of the representative in (2):

\[
        \Re\frac{F_B(d)}{\gamma_{n,k_0}}
                      +\langle\sigma,\Re S^+\sigma\rangle\le0.            \tag{5}
\]

Indeed \(\langle\sigma,b_{\rm all}\rangle=\int_B(|\nabla b|^2-\mu b^2)\le0\). The inequality is weak lower semicontinuity and strong \(L^2\) convergence of the second shell eigenfunctions with their **physical** normalization. For the equality, insert a cutoff equal to one near \(\bar B\) into the pairing. The exterior contribution vanishes by the free equation and zero outer trace. The imaginary part of the global wave representation gives \(b_{\rm all}=\Im(\alpha e^{ik_0 d\cdot x})+\Re S^+\sigma\). Reality of \(\sigma\) and (2) imply
\(\langle\sigma,\Im(\alpha e^{ik_0 d\cdot x})\rangle
=\Im(\alpha\overline{\widehat\sigma(k_0d)})=\Re(F_B(d)/\gamma_{n,k_0})\).
In the case of a hidden cell the potential of the possible silent addition \(\tau=L(f\mathbf1_{C_h})\) is \(f\mathbf1_{C_h}\), whose trace on \(Z\) is zero quasi-everywhere. Thus \(\langle\sigma,\Re S^+\tau\rangle=\langle\tau,\Re S^+\tau\rangle=0\). The real Green convolution is symmetric on compact \(H^{-1}\) sources by approximation, so the quadratic term in (5) is unchanged.

Write \(\nu=(n-2)/2\), and let \(y_{\nu,1}\) be the first positive zero of the Bessel function \(Y_\nu\). Suppose \(Z\) lies strictly inside a ball \(Q=B_R(c)\) with \(k_0 R\le y_{\nu,1}\). Set \(C=\operatorname{cap}_Q(Z)\), the infimum of \(\int_Q|\nabla\eta|^2\) over real smooth compactly supported cutoffs equal to one near \(Z\). With \(z(e)=F_B(e)/\gamma_{n,k_0}\), **every** receiving direction obeys

\[
                      |z(e)|^2 \ \le\ -C\,\Re z(d).                    \tag{6}
\]

To see the positivity needed here, the operator \(A_Q=-\Delta_Q^D-\mu\) is strictly positive because \(y_{\nu,1}<j_{\nu,1}\), the first positive zero of \(J_\nu\). On real sources supported compactly inside \(Q\), the quadratic form of \(\Re S^+\) dominates that of \(A_Q^{-1}\). Expand in real orthonormal hyperspherical harmonics \(Y_{lm}\) about \(c\), with radial functions \(u_l(r)=r^{-\nu}J_{l+\nu}(k_0 r)\) and \(v_l(r)=r^{-\nu}Y_{l+\nu}(k_0 r)\). Their Wronskian is \(2/(\pi r^{n-1})\). The real free Green kernel's radial coefficient is therefore \(-(\pi/2)u_l(r_<)v_l(r_>)\) by the outgoing condition and the radial flux jump. Subtracting the Dirichlet kernel leaves the separated terms
\[
 -\frac{\pi}{2}\frac{Y_{l+\nu}(k_0R)}{J_{l+\nu}(k_0R)}
       u_l(r)Y_{lm}(\omega)\,u_l(r')Y_{lm}(\omega').
\]
These terms are the regular Helmholtz extensions of the real free Green kernel's boundary values. Each multiplier is nonnegative because the first positive zeros of \(J_\alpha,Y_\alpha\) increase with \(\alpha\ge0\). The regular expansion converges with its derivatives on compact subballs, as is also seen from the geometric decay in \(l\) there. [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2) · [Bessel zero interlacing and monotonicity](https://dlmf.nist.gov/10.21)

By the positive resolvent Cauchy–Schwarz inequality, testing \(\sigma\) against \(\eta e^{-ik_0 e\cdot x}\) gives
\[
 |\widehat\sigma(k_0e)|^2
   \le \langle\sigma,A_Q^{-1}\sigma\rangle\int_Q|\nabla\eta|^2.
\]
The \(k_0^2\) mass of the complex plane cancels its gradient contribution exactly, since the cutoff is real. Now take the infimum over the cutoffs and use (5). In particular \(\Re z(d)\ge0\) rules out accumulation even without evaluating capacity, because the sound-soft plane has a nonzero scattered column.

There is a geometry-only consequence. The forward value \(z(d)\) belongs to the closed disk of center \(-C/2\) and radius \(C/2\). The optical theorem gives \(k_0\|F_B\|_2^2=\Im z(d)\le C/2\), using ordinary surface measure. To check the normalization, zero-fill the actual native total in \(B\) and take its compact complex source \(q\) on the outer wall. Its source field \(S^+q=U_B-e^{ik_0d\cdot x}\) holds globally with the zero filling, so \(\widehat q(k_0e)=z(e)\). Testing the zero total trace against \(\bar q\) gives \(\overline{z(d)}+\langle\bar q,S^+q\rangle=0\). The imaginary part of the potential pairing is its outgoing flux \(k_0\|F_B\|_2^2\) by Green's formula. The cross-section bound for an entire quadrature now shows
\[
 C\ \ge\ \frac{16 k_0(2\pi/k_0)^{n-1}}{|S^{n-1}|(1+\rho_n)},
                      \qquad \rho_n<1 .
\]
The constant \(\rho_n\) and the physical glancing argument are given in the [entire-quadrature cross-section bound](../entire-phase-glancing-test.md).

In three dimensions \(\gamma=1/(4\pi)\), \(y_{1/2,1}=\pi/2\), and one can take \(\rho_3=1/3+\sqrt{1+\pi^{-2}}/(2\pi)<0.501\). If the interior nodal interface of the two-cell filled eigenfunction lies in a closed ball of radius \(r<\pi/(2k_0)\), use its concentric \(R=\pi/(2k_0)\) guard. Its capacity upper bound is \(4\pi rR/(R-r)\) by the radial harmonic condenser solution. A sequence of buried matches therefore requires
\[
                 k_0r\ \ge\ \frac{2\pi}{4+(\pi/2)(1+\rho_3)}
                             >0.988.                                    \tag{7}
\]
In dimension two \(\gamma=e^{i\pi/4}/\sqrt{8\pi k_0}\) for the outgoing convention \(e^{ik_0r}r^{-1/2}\). Take \(R=y_{0,1}/k_0\). The corresponding capacity upper bound for an interface contained in the concentric closed disk of radius \(r<R\) is \(2\pi/\log(R/r)\). Thus
\[
             k_0r\ \ge\ y_{0,1}\exp[-\pi(1+\rho_2)/8]
                       >y_{0,1}e^{-\pi/4}>0.4074 .
\]
Here \(y_{0,1}=0.893576966\ldots\). These bounds on \(k_0r\) also hold trivially if \(r\ge R\). Consequently an interface contained in a ball of radius \(0.98/k_0\) in three dimensions or \(0.40/k_0\) in two yields a uniform positive exclusion interval above \(\lambda_3(B)\) for **every** direction. Any hypothetical sequence approaching the threshold would have a converging direction and the deficient endpoint just excluded.

The source and energy conditions concern the relaxed limit of the measured companion. Their validity alone does not establish realizability by smooth inner solids. Local jump and passivity conditions supply different tests after the companion has been continued on the cells. The three-domain case may have unbounded physical companion norms and is outside the source-support argument. [Passive interface condition](../exterior-cauchy-data-for-a-passive-nodal-screen.md)
