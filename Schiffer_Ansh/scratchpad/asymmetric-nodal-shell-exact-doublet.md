# Two strictly convex analytic ovals with a double resonance and no plane-wave return

There exist strictly nested planar sound-soft ovals, **each with trivial Euclidean symmetry group**, whose shell has a Dirichlet eigenvalue of exact multiplicity two at any prescribed positive frequency, whose two walls are zero contours of the same nonzero regular Herglotz wave, and which have different full scattering columns at every single plane-wave direction at that frequency. The extra regular channel uses up the room a traveling wave and its time reversal would need. [Angular-measure criterion](nested-shell-returning-angular-measures.md)

## Experiment 1. Start with a double planar shell

Scale \(k=1\), let \(J_l\) denote ordinary Bessel functions, and take \(a,b\) to be the first and second positive roots of \(J_1\). They lie in \((3,4)\) and \((6,8)\), respectively. For instance evaluate the convergent \(J_1\) power series at \(3,4,6,8\) to get signs \(+,-,-,+\). Positive zeros are simple and have spacing greater than \(\pi\), by testing the Riccati equation for \(\sqrt r J_1(r)\), whose potential coefficient is \(1-3/(4r^2)<1\), between consecutive zeros and using the interval Dirichlet inequality. Positivity near zero and the sign at \(3<\pi\) exclude a first zero before 3.

On \(a<r<b\), the azimuth-one ground radial solution \(J_1(r)\) gives exactly two independent Dirichlet states at energy one, \(J_1(r)\cos\theta,J_1(r)\sin\theta\). Higher angular sectors have strictly larger first eigenvalue by adding the increasing centrifugal potential. The angular-zero ground Dirichlet eigenvalue is strictly below one by the same comparison. Its second Dirichlet eigenvalue is strictly above one: \(J_0'=-J_1\) gives Neumann conditions at both ends, and \(J_0\) has one zero between its two consecutive extrema (ordinary Bessel interlacing). Hence one is the second Neumann eigenvalue in this radial sector. Increasing the boundary Robin penalties from zero strictly raises this eigenvalue and then converges to its Dirichlet counterpart. Strictness follows already at finite penalty since a nontrivial Robin eigenfunction has a nonzero endpoint value. Thus the energy-one eigenspace is exactly the displayed doublet. [Bessel zeros and interlacing](https://dlmf.nist.gov/10.21)

## Experiment 2. Retain closed analytic nodal walls without preserving a mirror

Start from the real entire Herglotz wave \(u_0=J_1(r)\cos\theta\). Its two chosen nodal circles meet its vertical nodal diameter at four points \(p_i=(0,\pm a),(0,\pm b)\). These are nondegenerate saddles, with transverse radial and angular nodal lines. A small real analytic finite-Herglotz perturbation has a unique nearby critical point \(p_i(u)\) at each crossing by the implicit function theorem. Its critical value has first variation \(\dot u(p_i)\), since \(\nabla u_0(p_i)=0\).

Four explicit real Herglotz controls suffice. For the part even under \(y\mapsto-y\), take \(J_0(r)\) and \(J_4(r)\cos4\theta\). Their values at \(r=a,b\) have distinct ratios since \(J_4/J_0=1-24/r^2\) there. For the odd part use \(J_3(r)\sin3\theta\) and \(J_5(r)\sin5\theta\): their corresponding ratios differ since \(J_5/J_3=-3+48/r^2\). Thus the four point evaluations form an invertible matrix on these controls. In particular no mode of degree greater than nine is needed anywhere in the construction.

For an arbitrary further finite list of perturbation modes, solve with these four controls so that all four critical values stay exactly zero. Near each crossing the parameter-dependent real analytic Morse lemma identifies the two crossing analytic nodal arcs and carries the branch close to the old circle smoothly in the parameters. Away from the four crossings each circular branch is a regular analytic zero by the usual implicit function theorem. These neighborhoods overlap on uniquely defined branches, giving two global nested analytic closed radial graphs arbitrarily \(C^2\)-close to the old circles. In particular strict convexity persists. A perturbation whose four starting values vanish induces zero *first derivatives* of the four correction controls. For such a direction, the normal graph velocity at \(r_0=a,b\), away from the two crossings on that circle, is
\[
 h_{r_0}(\theta)=-\frac{\dot u(r_0,\theta)}{J_1'(r_0)\cos\theta}.
\]
The branch construction extends the quotient smoothly across the crossings.

Use \(v_c=J_3(r)\cos 3\theta\) as a fifth control. Its four evaluations vanish. The returning eigenvalue one is pinned by the continued wave \(u\). The sum of the two eigenvalues in its isolated cluster is real analytic in the parameters by the analytically pulled-back Dirichlet forms and finite-rank Riesz projection. Subtract one to get the other eigenvalue. Its derivative at the double point is the Hadamard quadratic form at the normalized second state \(J_1\sin\theta\), since the first state remains pinned and the trace of the two-by-two variation is the sum of its two diagonal entries.

At \(r_0=a,b\) the recurrences give \(J_1'=J_0,\ J_3=-4J_0/r_0\). Thus the \(v_c\) velocity is \(4(2\cos2\theta-1)/r_0\). Up to a nonzero common constant the derivative of the other eigenvalue is
\[
 \big[J_0(a)^2-J_0(b)^2\big]\int_0^{2\pi}\sin^2\theta(2\cos2\theta-1)d\theta\ne0.
\]
The angular integral is \(-2\pi\), and \(J_0(a)^2>J_0(b)^2\) follows by integrating \((J_0^2+J_0'^2)'=-2J_0'^2/r\) between the two extrema. A fifth implicit-function solve therefore restores the exact double eigenvalue for every sufficiently small remaining parameter. The four saddle controls and this fifth control use prescriptions about a proposed pair's geometry; they do not change the physical plane incidence.

## Experiment 3. Remove every rigid symmetry from both walls

Use a remaining scalar \(t\) multiplying the real finite-Herglotz perturbation
\[
 W=J_9(r)\cos9\theta+J_4(r)\sin4\theta+
 J_7(r)\sin7\theta+A J_5(r)\sin5\theta+B J_3(r)\sin3\theta .
\]
Choose the real \(A,B\) so that the final three terms vanish at \((0,a),(0,b)\); by oddness in \(\theta\) they then vanish on the negative axis there too. The determinant is nonzero, because \(J_5/J_3=-3+48/r^2\) at positive zeros of \(J_1\), and these two radii are distinct. The first two terms already vanish at all four crossings. The four saddle corrections have zero derivative in \(t\), including the contribution of \(v_c\). The remaining shape correction from \(v_c\) contains only angular degrees \(0,2\) in its first wall variation.

At either \(r_0\), after dividing by \(\cos\theta\), the first term has a nonzero \(\cos8\theta\) coefficient and no sine terms. The second has a nonzero \(\sin3\theta\) coefficient, as \(\sin4\theta/\cos\theta=2\sin3\theta-2\sin\theta\). The last three have a nonzero \(\sin6\theta\) term and only even sine degrees. Indeed they sum to a trigonometric polynomial divisible by \(\cos\theta\) since they vanish at its two zeros, and the highest sine degree follows by multiplying the result back by \(\cos\theta\). The required radial coefficients are nonzero: \(J_9(r)>0\) on \(0<r\le8\), since \((rJ_9')'=(81/r-r)J_9\) and the solution starts positive and increasing. Also
\[
 J_4/J_0=1-24/r^2,\qquad
 J_7/J_0=-24(r^4-80r^2+960)/r^5
\]
at the \(J_1\) zeros. For \(J_4\) use \(a<4<\sqrt{24}<6<b\). For \(J_7\) positivity up to \(a<4\) follows as before. At \(b\), \(36<b^2<64\) lies strictly between the two roots \(40\pm8\sqrt{10}\) of the quadratic in \(r^2\). [Bessel recurrences](https://dlmf.nist.gov/10.6)

Recenter each solid at its own centroid. At a circular base recentering changes only the first harmonic of the first radial variation. The third mode stays pure sine, the eighth pure cosine, and the sixth has a nonzero sine component. A rotation symmetry of a small nonzero member would have to preserve nonzero Fourier coefficients at degrees three and eight. These coprime degrees force the rotation to be the identity. If reflections existed on a sequence \(t\to0\), pass to a convergent sequence of reflection axes and divide the centered radial graph minus the original circular radius by \(t\); its first variation would have the limiting reflection symmetry. The pure cosine eighth harmonic admits only axes \(\alpha=m\pi/8\) and the pure sine third harmonic requires \(3\alpha=\pi/2\bmod\pi\). Their only common axis modulo \(\pi\) is \(\pi/2\). Reflection across that axis negates every even sine term, contradicting the nonzero sixth sine. Thus neither wall has any nonidentity Euclidean symmetry for all sufficiently small nonzero \(t\).

The pinned real Herglotz wave has smooth angular density and vanishes on both walls, so it is a non-atomic returning channel. If a traveling plane wave also returned, time reversal would produce a third independent shell state since the two atomic signatures have atoms at the distinct directions \(\pm d\). This contradicts the exact double eigenvalue. Dilation gives the claim at every prescribed \(k>0\).

The [standard-library numerical check](check-asymmetric-shell-doublet.py) gives \(A=0.61139952496764\), \(B=0.13675250319938\) and \(J_0(a)^2-J_0(b)^2=0.07214566591236\). It evaluates the first variations directly from the convergent Bessel series. The pure eighth cosine on the inner wall is relatively small, so a low-resolution symmetry plot alone would be unreliable.

| Reference radius | Eighth cosine | Third sine | Sixth sine |
|---:|---:|---:|---:|
| 3.83170597020751 | 0.003275662668 | 1.269315895666 | 0.058265655443 |
| 7.01558666981562 | −0.398100698035 | −1.024756085679 | −1.567580847456 |

**What worked.** Keeping a finite number of saddle values zero lets the closed nodal contours survive perturbations which break their crossing mirror; one further scalar parameter restores an exact doublet. The resulting fixed pair has no shared geometric symmetry and still excludes every traveling plane. **What remains.** The construction uses a deliberately pinned Herglotz channel. No such channel has been proved for an arbitrary shell's eigenspace.
