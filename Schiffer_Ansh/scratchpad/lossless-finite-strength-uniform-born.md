# Geometric Taylor–Born summation for every bounded real strength

Let \(D\) be a fixed smooth outer solid with connected exterior, \(q>0\) a fixed smooth wall weight and \(K\Subset D\) a buried smooth sound-soft obstacle. Impose a real surface interaction of strength \(tq\) on \(\Gamma=\partial D\). One incident traveling plane produces the column \(F_t\); \(F_0=F_K\). We use the propagation factorization \(C=ZA\), the fixed outer conormal \(v=q^{-1/2}\partial_\nu U_D\), and the weighted background Green trace \(A=A_K\). These give
\[
 F_t-F_0=-t ZA^2(I+tA)^{-1}v,\qquad
 b_{j+1}=(-1)^{j+1}ZA^{j+2}v
\]
for the Taylor–Born coefficients at \(t=0\). In the outgoing normalization used here \(\Im A=kA^*Z^*ZA\); if the far convention has a different positive flux prefactor, replace \(k\) by that prefactor in the norm bounds. [Layer identities](born-summability-output-factor-audit.md)

For any \(T<\infty\), every \(|t|\le T\), and every buried obstacle star-shaped about a single point, the first \(2m\) of these coefficients approximate \(F_t-F_0\) with error \(O(\rho^m)\) for some \(0<\rho<1\) independent of \(K,t\). The rule is a scalar linear combination of these physical-model columns, and the constants may be chosen uniformly over a compact positive frequency band and incidence directions. Arbitrary buried obstacles satisfy the same conclusion on a compact band strictly below \(\sqrt{\lambda_1(D)}\).

## A uniform real-axis gap from the known exterior

The argument needs a class bound
\[
 \|A_K\|_{L^2(\Gamma)\to H^{1/2}(\Gamma)}\le M_1.
\]
This follows from the fixed-collar trace of the uniformly bounded zero-extended \(H^1\) layer field. The [star-shaped and subthreshold variational estimates](born-summability-output-factor-audit.md) supply precisely that stronger input-to-interior bound, including obstacles approaching the outer wall.

Use the wall norm for which \(\|f\|_{H^{1/2}}\ge\|f\|_2\). Write
\[
 \zeta(L)=\inf\{\|Z f\|_2:\ \|f\|_2=1,\ \|f\|_{H^{1/2}}\le L\}.
\]
For nonempty constraint set this quantity is positive by compactness in \(L^2\) and injectivity of the outer Dirichlet-to-far map \(Z\). Over a compact positive frequency band the same holds after taking the infimum over \(k\): \(Z(k)\) is continuous. If the set is empty use the value \(+\infty\).

For unit \(u\) and \(0<|t|\le T\), either \(\|(I+tA)u\|\ge1/2\) or \(\|Au\|\ge1/(2|t|)\). In the second case \(\|Au/\|Au\|\|_{H^{1/2}}\le 2TM_1\), and
\[
 \|(I+tA)u\|\ \ge\ |\Im\langle (I+tA)u,u\rangle|
 =|t|k\,\|ZAu\|^2
 \ \ge\ {k\,\zeta(2TM_1)^2\over4T}.
\]
Thus over \([-T,T]\) there is a positive uniform lower bound \(\nu\) for the least singular value of \(I+tA\), even if the buried shell has an eigenmode at \(k^2\). The case \(t=0\) has exact least singular value one. Invertibility follows from the Fredholm alternative since \(A\) is compact. This proof uses a single fixed outer exterior and uniform trace regularity, regardless of the inner obstacle's spectral variation.

For a fixed frequency, a finite lower bound for \(\zeta(L)\) can be certified using only the known exterior and \(L\). Retain \(J\) Laplace-wall modes so that every permitted \(f\) has \(L^2\) tail at most \(1/2\); the spectral definition of the \(H^{1/2}\) norm gives such a cutoff. For each retained normalized \(e_j\) find an angular density \(g_j\) with \(\|Z^*g_j-e_j\|_2\le1/(4\sqrt J)\), possible by density of the adjoint range. Testing each \(e_j\) coefficient and summing the squares gives
\[
 \zeta(L)\ge {\sqrt3/2-1/4\over(\sum_j\|g_j\|^2)^{1/2}}.
\]
Any approximate \(g_j\) that passes the displayed wall residual bound suffices. Continuity gives positive margins on small neighboring frequency intervals. Covering a compact band by finitely many such neighborhoods retains a common positive bound.

## A polynomial inverse with an explicit ratio

Write \(B=I+tA\), \(M=1+T M_1\), \(c=2TM_1\), \(\epsilon=\operatorname{sgn}t\), and \(L_B=B^2-i c\epsilon B\). For \(t=0\) the change of field is zero. Otherwise \(B_I=\Im B\) satisfies \(\epsilon B_I\ge0\), \(\|B_I\|\le c/2\), while \(B_R=\Re B\) is self-adjoint. Regardless of normality,
\[
 \Re\langle L_Bu,u\rangle
 =\|B_Ru\|^2-\|B_Iu\|^2+c\langle |B_I|u,u\rangle
 \ge\|B_Ru\|^2+\|B_Iu\|^2
 \ge\tfrac12\|Bu\|^2\ge\delta\|u\|^2
\]
with \(\delta=\nu^2/2\). Let \(L_0=M^2+cM\), \(\tau=\delta/L_0^2\), \(\rho=(1-\delta^2/L_0^2)^{1/2}\). Expanding the squared norm shows \(\|I-\tau L_B\|\le\rho<1\). The polynomial
\[
 P_m(B)=(B-i c\epsilon I)\,\tau\sum_{r=0}^{m-1}(I-\tau L_B)^r
\]
has degree at most \(2m-1\), and \(B P_m(B)=I-(I-\tau L_B)^m\). Therefore \(\|B^{-1}-P_m(B)\|\le\nu^{-1}\rho^m\). Substituting \(B=I+tA\) in \(-t ZA^2 P_m(B)v\) uses precisely the powers supplied by \(b_1,\ldots,b_{2m}\). The \(H^\ell\) far-field error is bounded by
\[
 T\,\|Z\|_{L^2\to H^\ell}\, M_1^2\,\|v\|_2\,\nu^{-1}\rho^m.
\]

The same rule is stable to a power of the error in its individual Taylor coefficients. To see this, take the scalar polynomial coefficient norm \(\sum_l |p_l|r^l\), where fixed \(r>0\) describes geometric growth of admissible noise with order. This norm is submultiplicative. In this norm \(I+tA\) as a polynomial in the formal \(A\) has bound \(1+Tr\), and \(I-\tau L_B\) has a bound \(H>1\) independent of \(K,t\). The error in summation from per-order noise at most \(\eta r^j\) is consequently \(O(\eta H^m)\). Balancing with \(\rho^m\) gives a positive Hölder power as \(\eta\downarrow0\). The exact [degree and noise lower bounds at infinite strength](passive-cayley-sample-minimax.md) apply on a concentric star-shaped family.

**What worked.** The lossless optical identity and the compact fixed-wall trace give a uniform lower bound at every bounded real coupling. A quadratic polynomial of the possibly nonnormal transmission operator then has a uniformly positive real part and permits geometric summation.

**Where it stops.** The lower bound degrades as the range of real strengths expands. At the infinite Dirichlet endpoint every scalar linear Taylor–Born rule has a worst-case concentric-ball error at least \(1/[k(N+1)]\) after \(N\) coefficients. Individual coefficients still require a model or a change of the physical configuration.
