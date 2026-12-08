# A six-column test for a chamber crossing an observed circle

Scale to \(k=1\). Enclose the true sound-soft obstacle in a disk and choose a strictly larger concentric reporting disk \(B=B_b\) with \(b<j_{0,1}\). The measured exterior field gives \(U=u+iv\) and \(P=p+iq=\partial_\nu U\) on \(\Gamma=\partial B\), with \(\nu\) pointing out of \(B\). At true radius at most \(2.367\), a rival forces a bounded native nonzero chamber \(C\) meeting \(\Gamma\) when \(2.367<b<j_{0,1}\). Its open intervals on \(\Gamma\) form one mask \(I_1\); the remaining nonzero intervals form \(I_2\). Keep only masks of positive length. Each must respect observed connections of the nonzero field. [Chamber crossing and four-column test](311-chamber-traces.md)

For each mask \(I_i\), append the amplitude trace \(f_i=\mathbf1_{I_i}|U|\) to the two quadrature traces \(\mathbf1_{I_i}u,\mathbf1_{I_i}v\). The resulting test has six columns when both masks occur. The empty-disk Helmholtz Dirichlet-to-Neumann operator is denoted by \(\Lambda\). All boundary integrals and pairings below use arclength.

## A density computed from the normal current

On the phase circle \(\mathbb R/(2\pi\mathbb Z)\) form the signed measure
\[
 \sigma_i=(\arg U)_*\!\left(\mathbf1_{I_i}\Im(\bar U P)\,dS\right).
\]
Require \(\sigma_i(S^1)=0\). Let \(s_i\) be the unique mean-zero periodic function of bounded variation with \(s_i'=-\sigma_i\) in distributions and put \(l_i=-\operatorname*{ess\,inf}s_i\).

To verify the sign, take the part of \(B\) belonging to \(C\) for the first mask, and the remaining native fluid for the second. Write \(V_i\) for this region and \(U=\rho e^{i\theta}\) off its zeros. Push forward \(\rho^2|\nabla\theta|^2\,dx\) from \(V_i\) by the phase, obtaining a finite positive measure \(\mu_i\). For every smooth periodic \(h\), current conservation gives
\[
            \int h'\,d\mu_i=\int h\,d\sigma_i.
\]
Indeed \(J=\Im(\bar U\nabla U)=\rho^2\nabla\theta\), and \(\operatorname{div}(h(\theta)J)=h'(\theta)\rho^2|\nabla\theta|^2\). A cutoff from zero to one on \(\epsilon<\rho<2\epsilon\) makes the flux identity valid on a chamber with irregular zero boundary. Its error is bounded by a constant times the integral of \(|\nabla U|^2\) on that shrinking band. For the complementary region subtract the chamber identity from the native identity. Taking \(h=1\) gives the required zero mass. Thus \(\mu_i'=-\sigma_i\), so \(\mu_i=(c_i+s_i)\,d\theta\), where \(2\pi c_i=\mu_i(S^1)\). Positivity implies \(c_i\ge l_i\). This construction includes atoms of the boundary pushforward. [Angular energy and its density floor on one guard](../limits-of-all-angular-guard-tests.md)

## The measured matrix

Within mask \(i\) order the columns as \(u,v,\rho\), including the indicator in their boundary traces. The symmetric matrix \(T\) has zero blocks across distinct masks and diagonal blocks
\[
 \begin{pmatrix}
 \int_{I_i}up & \int_{I_i}u q & \int_{I_i}\rho p\\
 \int_{I_i}u q & \int_{I_i}v q & \int_{I_i}\rho q\\
 \int_{I_i}\rho p & \int_{I_i}\rho q &
 \int_{I_i}\Re(\bar U P)-2\pi l_i
 \end{pmatrix}.
\]
The required zero mass ensures \(\int_{I_i}u q=\int_{I_i}v p\). With \(g_j\) running over all retained traces, a genuine chamber and a true solid with nonempty interior require
\[
             T-\big[\langle g_j,\Lambda g_m\rangle\big]_{jm}\ \succ\ 0 .
                                                               \tag{1}
\]
Failure for every admissible assignment on a forced reporting circle excludes the last rival at that datum. The two amplitude columns couple even though their traces have disjoint supports, through \(-\langle f_1,\Lambda f_2\rangle\).

For the proof let \(a(y,z)=\int_B(\nabla y\cdot\nabla z-yz)\). Extend the native quadratures by zero from each assigned region across the remaining disk as in the four-column test. Their pointwise Euclidean norm is the corresponding native amplitude extension, again in \(H^1(B)\). For two different masks all native pairings vanish. Within a mask, testing each native quadrature equation against a restricted quadrature or the restricted amplitude gives the displayed entries involving \(p,q\). This follows by testing up to the rim with a smoothed radial cutoff as in the four-column proof; the tests have zero trace on the intervening zero walls. For the amplitude diagonal subtract the phase energy from the sum of the two quadrature diagonals, using \(|\nabla U|^2=|\nabla\rho|^2+\rho^2|\nabla\theta|^2\) off the zeros and the Sobolev zero-set gradient identity. The resulting native diagonal is \(\int_{I_i}\Re(\bar U P)-2\pi c_i\).

Subtract from every native column its regular empty-disk Helmholtz lift with the same trace. Their Gram matrix in \(a\) is the matrix in (1) with \(c_i\) in place of \(l_i\), by orthogonality to \(H^1_0(B)\). The form is coercive there. If a linear combination of the differences is zero, its combined lift vanishes on open true material and hence throughout \(B\). On an open native patch of each active mask the combination then gives \(A\cos\theta+B'\sin\theta+D=0\). A nonconstant relation would restrict the phase to finitely many values, forcing a real quadrature to vanish on a fluid ball. Continuation to the connected exterior contradicts the incident traveling wave and the decay of the scattered field. Thus all coefficients vanish. The true Gram matrix is positive definite, and replacing \(c_i\) by \(l_i\) adds a nonnegative diagonal matrix. This proves (1).

## A circle on which the four-column matrix passes

Fix any reporting radius as above. With polar angle \(t\), prescribe the analytic collar data
\[
 U(t)=\sin t\,e^{it},\qquad P(t)=(L+iA\cos 6t)U(t),\quad A>0 .
\]
Use the two open semicircles as masks. The data are finite trigonometric polynomials, so solving the radial Helmholtz Cauchy equations on a collar realizes both traces. On each semicircle \(u^2,v^2,uv\) have only even angular orders at most four. Their integrals against \(\cos6t\) on each semicircle vanish. Consequently both current masses are zero, and the old four-column matrix is independent of \(A\). Its native part is \(L\) times the \(L^2(\Gamma)\) Gram matrix of four independent traces. Choose \(L\) large enough that the old matrix is positive definite.

Both semicircles map onto phases \(0<\theta<\pi\). On either mask \(\sigma_i=bA\sin^2\theta\cos(6\theta)\,d\theta\) on that half-circle and vanishes on the other half. There \(s_i/(bA)=-\sin(6\theta)/12+\sin(4\theta)/16+\sin(8\theta)/32\), extended by zero on the other half. It has zero mean and takes value \(-1/12\) after division by \(bA\) at \(\theta=3\pi/4\). Thus \(l_i\ge bA/12\). The measured radial term \(\int_{I_i}\Re(\bar UP)=L\int_{I_i}|U|^2\) and the empty-disk amplitude pairing are fixed. The amplitude diagonal in (1) becomes negative for sufficiently large \(A\). This distinguishes the tests on analytic collar data. Realization of these illustrative data by a scattering obstacle and uniform rejection of the last rival at \(2.367\) remain open. [Uniform singleton radius](304-native-radius.md)
