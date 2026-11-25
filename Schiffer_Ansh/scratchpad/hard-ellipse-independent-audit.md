# Independent audit of hard-ellipse uniqueness at arbitrary incidence

I checked the all-frequency [hard-ellipse argument](hard-ellipse-all-k.md), including its large-angle transport, grazing expansions, and use of complex reflections. The audit supports its theorem for a single sound-hard planar ellipse against every admissible \(C^2\) rival, at any prescribed incident direction and wavenumber. This note gives the computations where a lost power or a mistaken sheet would affect that conclusion.

## Experiment 1. Check the angular orders in both stages of transport

Set \(k=1,\ \ell=\log r,\ u=e^{i\theta},\ L=ru,\ m=r/u\). With complex transverse focal parameter \(\lambda\), put \(Z=L+\lambda/L,\ W=m+\bar\lambda/m,\ s=(Z+W)/2,\ y=(Z-W)/(2i)\). Write \(A=L-\lambda/L,\ C=m-\bar\lambda/m\). Differentiating gives
\[
 s_\ell=(A+C)/2,\quad s_\theta=i(A-C)/2,\quad
 y_\ell=(A-C)/(2i),\quad y_\theta=(A+C)/2 .
\]
In particular \(s_\ell y_\ell+s_\theta y_\theta=0,\ s_\ell^2+s_\theta^2=AC\). For \(|u|=B\gg1\), \(|r|\gg1\), \(|A|\asymp |r|B,\ |C|\le C_0(|r|/B+B/|r|)\). Thus
\[
 |s_\ell|\asymp |r|B,\qquad
 |AC/(r s_\ell)|\le C_1(1/B+B/|r|^2).
\]
These estimates hold even when \(m^2=\bar\lambda\); no division by a physical-coordinate Jacobian is made. The angular/radial equations are in confocal coordinates on the complex curve.

For the sign with dominant incident exponential \(E=e^{\pm i(s-r)}\), the outgoing/incoming errors in the gradient components after division by \(e^{\pm i s}\) are \(O(|r|^{1-p}e^{C B}/|E|)\) and \(O(|r|^{-p}e^{C B}/|E|)\), respectively, \(p=1/2\). Indeed the normalized far amplitude and its two derivatives have the finite-type bounds from the separated Cauchy traces. Its radial derivative has an additional factor \(r\) only on restoring the outgoing exponential. Taking the quotient \((y_\ell U_\ell+y_\theta U_\theta)/(rU_\ell)\) cancels the entire incident numerator, and gives \(|dy/dr|\le C|r|^{-p}e^{CB}/|E|\) with no condition on \(B/|r|^2\). Taking \(rU_\ell/[(s_\ell-r)U_\ell+s_\theta U_\theta]\) instead gives
\[
       dr/d(s-r)=-1+O(1/B+B/|r|^2+|r|^{-p}e^{CB}/|E|)
\]
when the displayed errors are small. The sign is consistent with an approximately constant \(s\) as \(r\) moves right.

In the first stage, \(B_0>\delta |r_0|^2\) and \(r\) moves horizontally right until \(|r|=H=(K|r_0u_0|/\delta)^{1/3}\). Its length is \(O(H)\), with \(H=O_\delta(B_0^{1/2})\) in this regime. Bootstrapping \(L/L_0\) close to one keeps \(B\le2B_0\), so \(\log|E|\ge M B_0/2\) makes the accumulated transverse error \(o(1)\). The exact identity
\[
  2iy=L(1-\bar\lambda/r^2)-r^2/L+\lambda/L
\]
then improves \(L/L_0=1+o(1)\) since \(|r|^2/|L_0|^2\to0\). Also \(s=iy+W\) and \(\sup |W|\le C(H^2/|L_0|+|L_0|/|r_0|^2)=o(B_0)\). Constancy of \(\Im r\) preserves the exponential margin. At the endpoint \(B_1/H^2\le2\delta/K\). This reasoning explicitly admits \(B_0\) larger than every given power of \(|r_0|\).

The second stage fixes \(\Im(s-r)\) and takes \(s-r=\zeta_1-v\), \(0\le v\le c_0|\zeta_1|\). In a tube around \(r_1+v\), \(|s|\asymp|\zeta_1|\), and the quadratic \(2s/r=(1+\bar\lambda/r^2)u+(1+\lambda/r^2)/u\) preserves the large-\(u\) inverse root with \(B\asymp|\zeta_1|/|r|\). Therefore \(1/B=O(c_0)+o(1),\ B/|r|^2=O(\delta)\), and \(e^{CB}/|E|\) is exponentially small in \(B_0\). The second slope bound improves the tube and continues its local ODE graph. Its endpoint has a bounded nongrazing angular subsequence in the wider far sector: \(|u|\asymp1/c_0\) is bounded above and well separated from one after choosing \(c_0\) small. That endpoint is forbidden by the bounded non-grazing transport argument. The case \(|u|^{-1}=B\) follows by exchanging the two isotropic coordinates and conjugating \(\lambda\).

The [arithmetic check](hard-ellipse-transport-check.py) tested the two conformality identities and the first transport stage for the exact incident field on principal and oblique axes. Its 80 cases reached \(B=|r|^7\); the largest scaled identity residual was \(1.87\,10^{-16}\). The maximum relative change in \(L\) on the first stage was \(1.31\,10^{-4}\). These checks illustrate the two regimes. The estimates above justify the argument at unbounded angular parameter.

**What worked.** The transverse derivative estimate has no \(B/|r|^2\) loss, so it can be used before the phase derivative estimate is valid. **What could fail.** A direct use of the phase derivative at the initial point would have an uncontrolled denominator for \(B\gg|r|^2\).

## Experiment 2. Check the reflection sign and the four complex branch lines

For outgoing or incoming sign \(\sigma=\pm1\), changing the transverse center from zero to \(Y\in\mathbb C\) multiplies the far amplitude by \(e^{\sigma iY\sin\psi}\), since the old radius at \((0,Y)+R(\cos\psi,\sin\psi)\) is \(R+Y\sin\psi+O(1/R)\). Evenness at that complex center therefore says
\[
             F_\sigma(\psi)=e^{-2\sigma iY\sin\psi}F_\sigma(-\psi).
\]
This is exactly the amplitude of the field reflected by \(y\mapsto2Y-y\). The continued compact layer evaluated at the reflected complex point is incoming/outgoing on the real far exterior by the large-radius differentiated kernel asymptotics for bounded transverse translations. Its incident wave \(e^{\sigma i s}\) is unchanged. Rellich equality thus identifies the holomorphic germs. In isotropic coordinates the transformation is \((Z,W)\mapsto(W+2iY,Z-2iY)\).

Write \(Z=f e^{i\gamma}\cosh a,\ W=f e^{-i\gamma}\cosh b\), with independent logarithms \(a,b\). Off the preimages of the four branch lines the cover is connected; algebraically the parameter domain is the product of two planes punctured at the points \(i\pi\mathbb Z\). If the positive \(Z\)-branch line had trivial continuation on every sheet, continuation on circuits near both \(a=0\) and \(a=2\pi i\) would give the global identities \(a\mapsto-a\) and \(a\mapsto4\pi i-a\) with \(b\) held fixed. Their composition gives period \(4\pi i\) for \(a\). The known angular period \((a,b)\mapsto(a+2\pi i,b-2\pi i)\) gives the same period for \(b\), hence also invariance under shifting both by \(4\pi i\). For the negative \(Z\)-branch line use the adjacent preimages \(a=\pi i,3\pi i\); their two reflections give the identical period. The \(W\) cases interchange \(a,b\).

Simultaneously shifting \(a,b\) by \(4\pi i\) is two positive large radial windings at a fixed real angle. On such a loop \(\sqrt{(Z-Z')(W-W')}\) winds once per full winding for every real compact source. The loop may be homotoped to an ordinary large polar-radius loop without a zero of either factor; the displacement is \(O(1/r)\). The Hankel continuation for the incoming sign gives \(H_n^{(2)}\mapsto H_n^{(2)}+4J_n\) per positive winding; for the outgoing sign the coefficient is \(-4\). A nonzero outgoing/incoming cylindrical mode necessarily gives a nonzero \(J_n(r)e^{in\psi}\) contribution, by angular orthogonality as functions of radius/angle on the exterior. The far field is nonzero because the Neumann plane-wave load is nontrivial. Thus the double winding cannot be a period. This proves the genuineness of each branch line somewhere on the full continuation.

If a reflected and original germ agree, a path to a genuine singular sheet and its small transverse circuit may be deformed off the extra reflected hyperplanes while preserving its homotopy in the original regular base. Finite unions of additional complex lines in \(\mathbb C^2\) admit such small path perturbations; choose a generic point on the subject line outside all line intersections. Unless that line is also in the reflected arrangement, the reflected germ continues on every sheet over the small disk spanning the circuit, a contradiction. Preservation of the two \(Z\)-lines reads
\[
        \{\pm f e^{i\gamma}\}=\{2iY\pm f e^{-i\gamma}\}.
\]
Their average gives \(Y=0\); their difference gives \(e^{2i\gamma}=\pm1\). This excludes oblique incidence. At either principal axis the physical evenness follows directly by reflecting the true boundary-value problem.

**What worked.** It suffices that monodromy at each line be nontrivial on some accessible sheet. The scattering far-field shift fixes the sign and factor two in the complex reflection.

## Experiment 3. Check both grazing cases and the integer expansion

For bounded nongrazing physical angles the disk's transport carries over because locally \(b=s/R\) is a regular angular coordinate; all far expansions are uniform there. The limiting transported angular derivative is \(1-b_*^2\), so a growing incident exponential would force the opposite physical far amplitude to vanish on an actual angular interval. Forward nonvanishing excludes this.

At backward grazing on the tilted sector, \(\Im(s-R)<-c|s|\); the outgoing incident gradient dominates. Hence a trajectory continued toward infinity on the backward ray has \(y'=O(e^{-c'|s|})\) and \(y\to Y\). Incoming tangency then gives an exponentially small transverse derivative of the incoming *scattered* field on \(y=Y\), after dividing by the incoming radial factor. The translated polar transport recurrence makes each odd derivative of its far amplitude at the backward pole zero: the \(j\)-th transport coefficient is a nonzero scalar times the \(2j\)-th angular derivative of \(F_0\), plus lower even angular derivatives. Its derivative at the pole vanishes at every order. Thus the amplitude is reflection-even there; periodic real analyticity gives global reflection. The preceding branch calculation yields \(Y=0\) and axial incidence. In that case reflection-evenness gives \(|y'|\le Ce^{-c'|s|}|y|\) near the limit zero, and an integral logarithmic bound excludes a nontrivial trajectory tending to it.

At forward grazing with \(\widehat\zeta=s-R\) bounded away from zero and \(s/R\to1\), one has \(|R\sin\psi|\asymp |R\widehat\zeta|^{1/2}\to\infty\). Thus the apparent \(b\)-derivative singularity in \(A_{\sigma,b}=O(1/|\sin\psi|)\) has \(R^{-1}A_{\sigma,b}=o(1)\). In particular the two derivatives at fixed \(s\) approach nonzero multiples of the forward amplitudes after the radiation normalization. The disk's bounded-lattice and short-transport contradiction applies on compact intervals of the appropriately scaled variable; the local chosen analytic angular chart persists because \(\widehat\zeta\) stays bounded away from zero there. This leaves \(\widehat\zeta\to0\), hence \(y=o(\sqrt{|s|})\).

The outgoing Cartesian trajectory continues to the logarithmic angle \(5\pi/4\) and along that ray by \(|y'|\le C(1+|y|)|s|^{-3/2}\). The integral on the circular arc is \(O(|s_0|^{-1/2})\), and so is the integral on the half-ray. In particular \(y\to Y\) for each individual continued trajectory. Forward physical \((s,y)\) coordinates have \(Z,W\) both large all along this construction; the exterior Joukowski inverses continue and no characteristic branch point is crossed. Relative to the principal angle \(-3\pi/4\), the incoming winding adds an outgoing principal field \(M\) with nonzero far amplitude and a purely incoming term. Along this ray the latter and the reflected incident wave divided by \(e^{is}s^{-1/2}\) are exponentially small, also after a bounded transverse displacement and first differentiation. Both the physical outgoing continued-wave expansion and \(M\)'s principal outgoing expansion are valid on the indicated respective Hankel sectors. Multiplication of \(s^{-1/2}\) by a fixed phase from the two determinations does not affect their orders.

For bounded \(y\), write \(M=e^{is}s^{-p}\sum s^{-j}M_j(y)\) as a full asymptotic expansion. The coefficients are polynomials by Taylor expansion of the polar angle and radius, with finite-order differentiated remainder estimates from the compact layer. Direct substitution gives \(M_0''=0\) and
\[
   M_{j+1}''=2i(j+p)M_j-(j+p-1)(j+p)M_{j-1}.
\]
The \(M_j\) cannot all vanish, since their values and first derivatives at \(y=0\) would give both value and first angular derivative zero for every polar transport coefficient, forcing all jets of the far amplitude to vanish. If \(m\) is the first nonzero index, \(M_m\) is affine. The conormal equation \(M_y-y'M_s=O(\operatorname{poly}(|s|) e^{-c|s|}e^{is}s^{-p})\) on the bounded trajectory, with \(y'\to0\), forces its slope to vanish. Its value is then a nonzero constant \(C\). Thus
\[
 \frac{M_y}{M_s}=\frac{\kappa(y-Y_*)}{s}+O(|s|^{-2}),
       \qquad \kappa=2(m+p)>0 .
\]
The denominator is bounded below by a positive multiple of \(|e^{is}s^{-p-m}|\) near the limiting transverse position. Since \(s y'=o(1)\), that limit is \(Y_*\).

The expansion of this bounded solution has only integer powers. On the ray \(s=e^{i\delta} t\), the difference \(w=y-Y_*\) satisfies \(dw/dt=(\kappa/t)w+O(t^{-2})\), so integration of \(t^{-\kappa}w\) from infinity gives \(w=O(t^{-1})\). At each following order the \(t^{-j-1}\) residual has a unique cancellation by a multiple of \(t^{-j}\) because \(-j-\kappa\ne0\), and the next remainder equation has linear factor \(\kappa/t+O(t^{-2})\). Integration again gives the next order. Uniformity of the quotient's finite expansions and their first \(y\)-derivatives on a neighborhood of \(Y_*\) justifies Taylor substitution. The ODE supplies the corresponding expansion of \(y'\).

By the other, outgoing-total tangency, \(i y'\) plus \(s^{-1/2}\) times an integer-power series evaluated on this solution vanishes to every order. The integer and half-integer orders cannot coincide. Every integer coefficient of \(y'\) is zero, so \(y-Y_*\) is flat in \(1/s\). Transferring the outgoing conormal to the constant line now forces the first transverse derivative of each translated outgoing coefficient to vanish, giving the physical outgoing far-amplitude reflection by the same transport recurrence as at the backward pole. The characteristic-line result again gives \(Y_*=0\) and axial incidence. The integrable \(|y'|\le C |s|^{-3/2}|y|\) then makes the trajectory exactly axial, contradicting the selected nonaxial real arc.

**What worked.** The leading outgoing monodromy coefficient on the line is proved constant and nonzero before dividing by \(M_s\). Its order \(m\) may exceed zero. An incoming backscatter or added-wave zero at a pole does not invalidate the argument.

## Experiment 4. Recover the radius and compare two-sided Neumann contours

The angular projection \(u\mapsto b=(u+u^{-1})/2\) is proper. A real \(b_0>1\) sufficiently close to one makes both complex outgoing forward-amplitude values at the two angular preimages nonzero. At that anchor, \(r^{p-2}e^{i(s-r)}J\) has a nonzero limit on both sheets on a smaller closed tilted sector, since \(\sin\theta\ne0\). This normalizes the Jensen and trace estimates on the far strip. For \(B\to\infty\) and \(|\Im(s-r)|\le M(1+B)\), the summands \([r(b-b_0)]^{-2}\) are in a cone of half-angle \(o(1)\). Shifting the anchor from one to \(b_0\) costs relative \(O(1/B)\); the Joukowski phase perturbation costs \(O(1/|r|^2)\), even for \(B\gg |r|^2\). The holomorphic trace's magnitude is \(O(e^{-\Re\ell})\). A nonzero trace would have logarithmic derivative of its modulus \(o(1)\) on the strip midline by the gradient estimate for its harmonic argument. Integration gives \(\log|T|=o(\Re\ell)\), inconsistent with that exponential upper bound. The existing angular trace and meromorphic-generator argument then fixes one real confocal radius on every nonaxial wall arc.

The exclusion of a second signed Neumann level has an independent interpretation. Any total field solving Helmholtz on a whole confocal annulus with homogeneous Neumann traces on both elliptical contours has a finite Mathieu angular expansion there. This follows by integrating the separated ODE against its conjugate and taking the angular eigenvalue above \(\sup 2q\cosh2\mu\). A finite expansion analytically continues to all logarithmic radii. If the field also continues on the same physical branch to a plane wave plus outgoing radiation at infinity, that is impossible, since its far-level traces converge weakly to zero with fixed positive limiting norm. No symmetry of such a field is required. In the scatterer proof the shell up to any proposed signed second level is available on the entire continuation, including through the open focal segment. Cases where an unrelated obstacle obstructs radial continuation through the proposed shell require separate information.

**Scope.** This verifies a planar theorem at all incidence angles. The transverse trajectory here is a single complex scalar, and planar cylindrical outgoing waves have a half-integer radial expansion relative to the incident wave. The proof does not by itself extend the conclusion to three-dimensional hard ellipsoids.
