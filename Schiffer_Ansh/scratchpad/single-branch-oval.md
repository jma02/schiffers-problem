# One-wave low-frequency uniqueness with one finite algebraic branch point

Let \(r=1/2\), choose the real branch positive at infinity, and take

\[
 f_\epsilon(t)=t+\epsilon(1-r/t)^{3/2}.
\]

**Theorem.** For every sufficiently small fixed \(\epsilon>0\) the analytic Jordan obstacle with this exterior conformal map is uniquely identified by one sound-hard plane wave at all sufficiently small positive frequencies, uniformly in incidence direction, against all admissible planar hard rivals. The example has only a single inner branch point, at \(t=r\); neither a full inner natural boundary nor an enclosing inner contour is available. The proof links that point to the physical wall by a path forbidden to every strict rival.

## Experiment 1. Small-frequency estimates at the actual branch point

Translate by the real conformal constant \(\epsilon\) and apply the matching incident phase rotation. This preserves reflection about the real axis. Write \(s=\log|t|\), \(A=-\log r\), and \(X=2\cosh s\cos(\theta-\alpha)\). The Taylor coefficients of \((1-z)^{3/2}\) are \(O((1+n)^{-5/2})\). Thus the Laurent perturbation is \(O(\epsilon)\)-Lipschitz on \(|t|\ge r\) by the power-difference identity and \(\sum n|b_n|<\infty\), giving univalence on the whole closed exterior for sufficiently small \(\epsilon\). The derivative is bounded and stays nonzero there. Both properties persist under the translation.

On the inner cylinder use the fixed-shape real expansion

\[
 U=1+C(k,\alpha)+ikX+k^2Y+R,\qquad
 \Delta Y=-K,\quad Y_s(0)=0,\quad K=|tf'(t)|^2,
\]

with \(C\) a spatial constant, \(O(k^2(1+|\log k|))\). The function \(Y\) is real. The physical layer expansion in [low-k-limit.md](low-k-limit.md) gives \(R=O(k^3(1+|\log k|)^2)\) on compact physical collars; smooth elliptic estimates give the same bounds on the first derivatives. They hold also after differentiating in \(\alpha\): the incident wave and its derivatives have the same uniform Taylor estimates, and the fixed-boundary layer resolvent is independent of incidence. The exterior coefficients \(Y\), and their first two derivatives on any fixed physical collar, tend to those of the disk as \(\epsilon\downarrow0\), uniformly with one incident-angle derivative. For a direct verification, the exterior formula is \(Y=-L^2/2+H\), \(L=\Re(e^{-i\alpha} f)\), with harmonic Neumann correction \(H_s(0)=LL_s\) and at most logarithmic exterior growth. Its nonconstant Fourier modes on the physical side are obtained by dividing the wall flux modes by \(-|n|\) and multiplying by \(e^{-|n|s}\). The radial zero mode is the mean flux times \(s\); an arbitrary added constant is harmless. The wall coefficients, including their fixed derivatives, are \(O(\epsilon)\)-close to their disk values. This follows also on a fixed slightly complexified wall strip, since that strip stays strictly outside \(|t|=r\).

Apply the two characteristic wave triangles of [natural-boundary-foliation.md](natural-boundary-foliation.md) to \(Y\). Its source is \(-K\), uniformly bounded at exact width since \(f'\) is bounded. A single first derivative of the d'Alembert formula differentiates its initial displacement and creates only endpoint and characteristic-line integrals of the source. It requires no derivative of \(K\). On the reflected exterior wave triangle this bounds both \(Y\) and its first derivatives, including the imaginary angular derivative on its \(s=0\) edge. On the inward wave triangle the latter is the needed first derivative of the initial displacement, and the initial velocity is zero. Since complexified \(K-K_{\mathrm{disk}}\) is \(O(\epsilon)\) on both triangles, the same argument applied to the difference gives uniform \(O(\epsilon)\) closeness of \(\nabla Y\) to \(\nabla Y_{\mathrm{disk}}\) all the way to \(s=-A\), including after \(\partial_\alpha\). Additive constants may be fixed at one outer point.

For \(R\) the source apart from \(-k^2 K R\) is \(-k^2 K(C+ikX+k^2Y)\). The preceding bounds for \(Y\), including the complexified triangles, give forcing \(O(k^3(1+|\log k|))\). The two d'Alembert estimates and their once-differentiated versions therefore yield \(\|\nabla R\|_\infty+\|\partial_\alpha\nabla R\|_\infty=O(k^3(1+|\log k|)^2)\) on the entire inner annulus. On each strict subannulus the compact analytic estimates also give every needed second spatial derivative with \(o(k^2)\) error and \(O(\epsilon)\) for changes of static derivatives.

There is a sharper modulus for the gradient of \(W=U-1-ikX\) along the terminal radial ray. In the notation of [lacunary-singular-wall.md](lacunary-singular-wall.md), the individual majorants of \(tf'(t)\) have tails \(O(\epsilon n^{-3/2})\) at the exact widths. The convolution majorant of \(K\) has bounded \(\ell^1\) mass and truncated first moment \(O(1+\delta^{-1/2})\), since

\[
 \sum_{n\ge1}\min(n,1/\delta)n^{-3/2}=O(\delta^{-1/2}).
\]

Equations (2)–(4) in that note use only the stated majorants, so the same proof gives

\[
 |D^2 W(-A+\delta,\theta)|\le C k^2(1+|\log k|)^2+C k^2\delta^{-1/2}.
 \tag{1}
\]

Integrating in \(\delta\) gives a continuous gradient limit on the ray with modulus at most \(C k^2(1+|\log k|)^2\delta+ C k^2\sqrt\delta\). All constants in this result may depend on the fixed \(\epsilon\).

**What worked.** The uniform first-derivative expansion reaches the true algebraic edge; the additional weighted estimate separates its square-root variation from the \(O(k)\) static gradient.

**Where a compact collar stops.** Uniform first derivatives without their modulus at the inner endpoint do not exclude a rival boundary tangent to the probing ray at its limiting point.

## Experiment 2. The branch point cannot be reached from a rival exterior

Write \(z=f(e^{s+i\theta})\), \(p=f(r)\), and approach on the real ray \(\theta=0,\ s=-A+\delta\). The conformal differential from \((s,\theta)\) to \((x,y)\) is \(c(\delta) I\) there, with

\[
 c(\delta)=e^s f'(e^s)=r+\tfrac32\epsilon\sqrt\delta+O_\epsilon(\delta).
\]

Moreover \(|z-p|=O_\epsilon(\delta)\), and \(|\nabla X(-A,0)|\ge 2\sinh A\) uniformly for all \(\alpha\). If the ray's final portion is in the rival exterior and the continued \(U\) agrees there with its physical field \(u'\), the endpoint belongs to the exterior closure. A sound-hard field on a \(C^2\) boundary has a \(C^{1,\beta}\) exterior trace and neighborhood bound for each fixed \(\beta<1\), by boundary Schauder regularity. This includes the case where the endpoint itself is an exterior point. The gradient limit and the nonzero static bound imply \(|\nabla\Im u'(p)|\ge c_0 k\) for small \(k\). Along the ray one has

\[
 \nabla_{\rm cyl}\Im U=c(\delta)\nabla_{\rm phys}\Im u'(z).
\]

Subtract its value at \(\delta=0\) and divide by \(\sqrt\delta\). For any \(\beta>1/2\), variation of the physical gradient contributes \(O_{u',k}(\delta^{\beta-1/2})\to0\). The lower limit of the resulting norm is at least \(3\epsilon c_0 k/2\) from the nonzero variation of \(c(\delta)\). On the parameter side \(k\nabla X\) contributes \(O(k\sqrt\delta)\), and the upper limit from (1) is at most \(C k^2\). This is a contradiction when \(k\) is sufficiently small depending on \(\epsilon\). Crucially, the rival's Schauder constant may be arbitrary, since its term disappears at fixed \(k\) as \(\delta\downarrow0\).

**What worked.** A strictly fractional modulus in the conformal derivative, with nonzero coefficient in a fixed direction, separates the parameter gradient from a physical \(C^{1,\beta}\) gradient. This works with the endpoint lying on the rival wall as well as in its open exterior.

**Where it stops.** The argument needs a final exterior-side approach with identified fields. The remaining experiment supplies one for every incident direction.

## Experiment 3. Reach the singularity using the full complex data

Let \(J=k^{-3}((\Re U)_s(\Im U)_\theta-(\Re U)_\theta(\Im U)_s)\). An immersed rival wall in the chart can only meet \(J=0\) wherever the fields are identified from its exterior side. The disk limit from [the static Jacobian formula](nonellipse-static.md), at \(b=0\) and rotated in angle, is

\[
 J_0=-\tfrac12(\rho+\rho^{-1})(\rho^{-2}-1)
 \sin(\alpha-\theta)
 \left[1-\frac{4\rho^2}{1+\rho^2}\cos^2(\alpha-\theta)\right],
 \qquad \rho=e^s .
\]

Fix \(\rho_c=0.53<1/\sqrt3\). The estimates of Experiment 1 show:

1. On the two transverse rays \(\theta=\alpha\pm\pi/2,\ \rho_c\le\rho<1\), \(J\) has the corresponding nonzero disk sign uniformly in \(\alpha\), for sufficiently small \(\epsilon\) and then small \(k\). Near \(\rho=1\) divide the determinant by \(s\), using exact vanishing at \(s=0\) and \(C^2\) estimates on a fixed subcollar. Away from the wall the disk sign has a strict uniform margin.
2. On the entire circle \(\rho=\rho_c\), \(J\) is \(C^1\)-close in \(\theta\) to \(J_0\), uniformly in \(\alpha\). The disk has exactly two simple angular zeros there, with uniform nonzero slope since the bracket is strictly positive. Uniform derivative closeness on small neighborhoods of those zeros and uniform function closeness off them give exactly two simple zeros of \(J\). Its two sign sets on that circle are consequently each connected.
3. On the terminal ray \(\theta=0,\ r<\rho\le\rho_c\), \(J-J_0\) is \(O(\epsilon)+o_k(1)\) in the uniform \(C^1\) norm in \(\alpha\), by the endpoint estimates. Both determinants vanish identically on this ray at \(\alpha=0,\pi\) by physical reflection symmetry and analytic continuation. Thus their difference is bounded by \(C(\epsilon+o_k(1))|\sin\alpha|\); use the derivative estimate and distance to the nearest multiple of \(\pi\). Here \(J_0/(-\sin\alpha)\) is bounded below by a positive constant throughout the radial interval, because \(4\rho_c^2/(1+\rho_c^2)<1\). For all \(\sin\alpha\ne0\) the terminal sign is therefore strictly nonzero and constant along the ray. The smallness choices are independent of \(\alpha\) even as it approaches an aligned direction.

Suppose there is a strictly nested rival without wall contact; the fixed-shape low-frequency phase comparison and the planar contact theorem reduce to this case. Start at the true wall on the one of the two transverse rays whose sign at \(\rho_c\) equals that of the terminal ray. Enter along that transverse ray, traverse the connected sign component of the fixed circle to \(\theta=0\), and continue down that ray to \(r\). After leaving the true wall the entire path before its endpoint has nonzero determinant. Its image is an ordinary physical path since \(f\) is injective and regular on the open annulus. A first rival wall contact before the endpoint is impossible by the determinant condition and unique continuation along the preceding exterior part. Thus the endpoint is physically approached in the exterior, contradicting Experiment 2.

For the two aligned incidences \(\sin\alpha=0\), follow the real ray directly from \(\rho=1\) down to \(r\). Symmetry gives zero transverse derivative. The longitudinal derivative of \(\Im U/k\) is nonzero throughout this open ray: use \(|X_s|=2|\sinh s|\), the uniform first-derivative estimate away from the true wall, and the compact second-derivative estimate plus exact \(U_s=0\) near \(s=0\). At any interior first rival contact the smooth nonzero gradient field of the analytic continuation has the ray as its trajectory. Its normal derivative vanishes on a nearby arc of the rival, by local continuation from the exterior side. The rival wall through that point must coincide locally with the ray by ODE uniqueness, contradicting first contact from a wall-free open ray. Again Experiment 2 excludes its endpoint. The empty rival is already excluded by the directional support point. This proves the stated all-incidence threshold.

**What worked.** On a fixed inner circle the small-frequency Jacobian has only two sign components, and the transverse entrance rays reach both. This lets the path turn before approaching the single branch point. Reflection symmetry preserves the sign of the terminal Jacobian even for almost aligned illumination.

**Where it stops.** An arbitrary reference wall need not have this two-component determinant structure, an accessible branch point with a sub-Lipschitz derivative modulus, or symmetry preserving the final ray in the aligned directions. The theorem is for the actual deformed analytic obstacle at fixed \(\epsilon\). No corresponding assertion for all analytic obstacles follows.

## Experiment 4. A symmetry theorem with an arbitrary genuine singularity, including flat ends

The square-root modulus in Experiment 2 gives an independent endpoint test. A shorter endpoint argument yields the following more general theorem. Fix any \(0<r<1/\sqrt3\). Suppose the normalized exterior chart \(f(t)=t+a_0+O(t^{-1})\) is real symmetric, \(f(\bar t)=\overline{f(t)}\), and holomorphic on \(|t|>r\), with

\[
 \sup_{|t|>r}|f'(t)-1|<\epsilon_r
\]

for sufficiently small \(\epsilon_r>0\). Suppose \(f\) does not extend holomorphically through the positive real point \(t=r\). Then a single hard plane-wave far field identifies its obstacle for all sufficiently small \(k>0\), uniformly in incidence direction and rival shape.

Here \(f'\) bounded gives a continuous extension to \(|t|=r\); paths between two exterior points can bypass an obstructing disk along a circular arc at cost at most \(\pi/2\) times the length of their straight chord. Integrating \(f'-1\) on such paths (using limits at the inner circle when necessary) proves global univalence for small \(\epsilon_r\). Translate away the real constant \(a_0\). The Laurent expansion or Schwarz lemma gives \(|f'(t)-1|\le\epsilon_r r^2/|t|^2\), because \(f'-1\) has a double zero at infinity. Radial integration then bounds \(|f(t)-t|=O_r(\epsilon_r)\) on the whole inner annulus as well as on each fixed physical collar.

Pick any \(r<\rho_c<1/\sqrt3\). All the sign arguments in Experiment 3 carry over. Indeed the static correction on the true wall and the forcing \(K\) on both full angular wave triangles are \(O_r(\epsilon_r)\)-close to those for the disk, including the relevant incidence derivatives. The compact derivative estimates on the fixed circle \(\rho_c\) and the near-wall subcollar use the positive margin \(\rho_c>r\) and ordinary Cauchy estimates there. The uniform endpoint first derivative estimate uses only bounded \(f'\) via d'Alembert. Thus for each nonaligned incidence the same path reaches \(p=f(r)\), with

\[
 \inf_{r<\rho\le\rho_c}|J(\rho,0,\alpha)|\ge c_r|\sin\alpha|>0 .
\]

If \(p\) is in the open rival exterior, Experiment 8 of [natural-boundary-foliation.md](natural-boundary-foliation.md) forces the chart \(f\) to extend holomorphically at \(r\). Its split-coordinate accessibility hypothesis holds along the same path, since the reflected parameter \(1/\bar t\) always lies on the true exterior side. This contradicts the assumed genuine singularity. If \(p\in\partial D'\), the physical Jacobian tends to zero there by continuous physical gradients and the Neumann trace. The parameter Jacobian is that physical Jacobian multiplied by the bounded factor \(k^{-3}|tf'|^2\), contradicting the strict lower bound on this ray at fixed \(k,\alpha\). These are the only possibilities for a point approached from the rival exterior.

For aligned incidence the same axial trajectory argument reaches \(p\), and an interior exterior point is excluded in the same way. At a rival boundary endpoint, a physical gradient of \(\Im u'\) remains nonzero by the full first derivative estimate, bounded chart derivative, and \(|X_s(-A,0)|>0\). It points along the real axis, so that axis is the tangent line to the rival there. The ray \(x>p\) approaching from the true wall lies strictly in the rival exterior and carries zero normal derivative by symmetry of the continued field. Choose coordinates with exterior above the rival curve \(y=g(x)\). In coordinates based at \(p\), reverse the \(y\)-axis if needed. The ray then imposes \(g(x)<0\) for all sufficiently small \(x>0\), with \(g(0)=g'(0)=0\). The actual rival field is defined in the entire thin strip \(g(x)<y<0\) and satisfies both Neumann conditions. Rotate its complex phase so a nontrivial real component \(v\) vanishes at zero. The one-sided harmonic leading polynomial from [the planar hard-contact proof](hard.md) gives, after a sign choice, \(v>0\) and \(v_x>0\) throughout the strip at small \(x>0\). Integrating the Helmholtz equation up to the vertical face \(x=b\) gives \(\int_{g(b)}^0 v_x(b,y)\,dy=-k^2\int_0^b\int_{g(x)}^0 v\,dy\,dx\), which contradicts the signs. The proof of this local flux lemma needs only the actual rival domain and the other Neumann ray, so a smooth continuation through \(p\) from the true chart is unnecessary. This disposes of both aligned incidences.

As a separate example take \(0<\gamma<1\) and the real branch in

\[
 f(t)=t+\epsilon\exp\big(-(1-r/t)^{-\gamma}\big).
\]

Here \(1-r/t\) is in the open right half-plane. Its negative \(\gamma\)-th power has real part at least \(\cos(\pi\gamma/2)|1-r/t|^{-\gamma}\). Thus the perturbation and every derivative tend to zero at \(r\) faster than any power. On the rest of the closed exterior it is analytic with bounded first derivative. For sufficiently small positive \(\epsilon\) it meets the smallness hypothesis. It cannot be holomorphic through \(r\), since its perturbation there has zero Taylor series and is nonzero on the open annulus. The theorem applies even though no fixed finite derivative detects a blowup at the accessible endpoint.

**What worked.** A nonzero terminal Jacobian up to the endpoint eliminates a nonaligned hard boundary there. A one-sided Neumann contact flux eliminates an aligned boundary there. The split-coordinate Neumann condition eliminates an open exterior endpoint for both orientations. Together these leave no restriction on the order or type of the isolated genuine singularity.

**Where it stops.** The reference derivative must be close enough to the disk on the full indicated annulus, the singular marker lies at \(r<1/\sqrt3\), and the reflection symmetry is used for nearly aligned incidences. These hypotheses need not hold for a general analytic Jordan obstacle.
