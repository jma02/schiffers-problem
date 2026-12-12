# A hidden chamber occupies positive volume on both sides of every carrier phase

Fix a bounded open enclosure \(\Omega\subset\mathbb R^n\), \(n\ge2\), and a compact positive wavenumber interval \(I\). There are constants \(c>0\) and \(v>0\) depending only on \(\Omega,I,n\) with the following property. Let \(C\subset\Omega\) be any open set and let \(0\ne U\in H^1_0(C;\mathbb C)\) be a Dirichlet eigenfunction at \(k^2\), \(k\in I\). For every unit \(d\) and every real \(\alpha\), with \(p=e^{i(kd\cdot x+\alpha)}\), one has
\[
 \big|\{x\in C:\Re(\bar p U)<-c\|U\|_{L^2(C)}\}\big|\ge v,
 \qquad
 \big|\{x\in C:\Re(\bar p U)> c\|U\|_{L^2(C)}\}\big|\ge v .
\]
The two constants are uniform in the geometry and number of components of \(C\), the eigenspace multiplicity, and the normalization of its mode. In particular every bounded chamber of the physical field of a one-wave candidate in this enclosure spends at least \(v\) units of volume where its scattered amplitude exceeds **one**, the incident amplitude. The amount by which it exceeds one there is at least \(c\|U\|_{L^2(C)}\). The [subunit-threshold volume bound](volume-above-a-scattered-amplitude-threshold.md) is independent of enclosure size at every threshold strictly below one.

## A conserved current and a one-dimensional Dirichlet inequality

Let \(V\in H^1(\mathbb R^n;\mathbb C)\cap L^\infty\) have bounded support and suppose its current \(J=\operatorname{Im}(\bar V\nabla V)\) has distributional divergence zero. Suppose further that \(\Re(\bar p V)\ge0\) almost everywhere. Then either \(V=0\), or
\[
                 \int|\nabla V|^2>k^2\int|V|^2 .
\]

On \(\{\rho=|V|>0\}\) choose \(\theta=kd\cdot x+\alpha+\arg(\bar p V)\), where the last argument is in \([-\pi/2,\pi/2]\). On the bounded support this is bounded. The principal argument on that closed semicircle extends to a smooth real function of angle on the entire circle, by modifying it in a neighborhood of the opposite ray. With \(\chi_\epsilon(\rho)\) zero below \(\epsilon\), one above \(2\epsilon\) and derivative bounded by \(2/\epsilon\), use \(\chi_\epsilon(\rho)\theta\) as a compactly supported \(H^1\) test. A smooth spatial cutoff equal to one near the support may be inserted. The Sobolev chain rule gives \(\nabla\theta=J/\rho^2\) wherever \(\rho>0\), in the localized sense above any positive amplitude threshold. Testing the divergence is justified by \(J\in L^2\). The differentiated-cutoff error is bounded by a constant times \(\int_{0<\rho<2\epsilon}|\nabla V|^2\), which tends to zero. Since \(|J|^2/\rho^2\le |\nabla V|^2\), the limit gives \(J=0\) almost everywhere.

On almost every line parallel to \(d\) the restriction of \(V\) has an absolutely continuous representative, satisfies the hemisphere condition everywhere by continuity, and has zero longitudinal current almost everywhere. On each open interval where this representative is nonzero it has constant phase, as is seen by differentiating \(V/|V|\) on compact subintervals. The cosine of that constant phase minus the carrier phase must stay nonnegative. Every such interval therefore has length at most \(\pi/k\). The function is zero at both ends by continuity and bounded support. The one-dimensional Dirichlet Poincaré inequality on the intervals, followed by summation and integration over the transverse coordinates, yields
\[
                     \|\partial_d V\|_2^2\ge k^2\|V\|_2^2 .
\]
Equality or a smaller value for the *full* energy would force every transverse derivative to vanish. A boundedly supported \(L^2\) function invariant in even one transverse direction is zero, giving the strict assertion.

## Compactness gives a uniform volume charge

Normalize the eigenfunctions by \(\|U\|_2=1\) and extend them by zero. They have energy \(k^2\), and all have \(\|U\|_\infty\le M\) for a common \(M<\infty\). Indeed the Dirichlet heat semigroup on an arbitrary open set is dominated in absolute value by the free Gaussian semigroup. Applied to a normalized eigenfunction this gives \(\|U\|_\infty\le e^{sk^2}(8\pi s)^{-n/4}\) for any \(s>0\). Their currents are distributionally divergence free on all of \(\mathbb R^n\), by taking the imaginary part of the weak eigenfunction identity tested against \(\varphi U\) for an arbitrary real smooth compactly supported \(\varphi\). [Heat bound for chamber modes](volume-above-a-scattered-amplitude-threshold.md)

In fact one can use the larger collection of all unit vectors \(V\in H^1(\mathbb R^n)\) supported in \(\bar\Omega\), satisfying \(\|V\|_\infty\le M\), \(\|\nabla V\|_2^2\le k^2\) and \(\operatorname{div}J(V)=0\). This collection, jointly with \(k\in I\), is compact in the strong \(L^2\) topology. To see closedness along a subsequence, take weak \(H^1\) and strong \(L^2\) limits, using a fixed larger ball for Rellich compactness. Strong convergence of the fields and weak convergence of gradients pass the current identity to the limit against smooth tests. All the other defining inequalities pass to the limit as well.

On this compact collection, together with \(d\in S^{n-1}\) and \(\alpha\bmod 2\pi\), the continuous quantity \(\|(\Re(\bar pV))_-\|_2\) has a strictly positive minimum \(m\), by the preceding energy inequality. If the collection is empty the original assertion is vacuous. Take a ball \(Q\) containing \(\bar\Omega\), put \(c=m/(2|Q|^{1/2})\), and split the squared norm at height \(c\). The part up to that height contributes at most \(m^2/4\); the remainder is bounded by \(M^2\) times the volume of the strict superlevel. This gives \(v=3m^2/(4M^2)\). Replacing \(\alpha\) by \(\alpha+\pi\) gives the positive half-plane bound. Rescaling the normalized eigenfunction proves the theorem. The compactness argument supplies no numerical value for \(m\).

## A volume ceiling suffices even for arbitrarily long chambers

The constants can in fact be chosen in terms of \(n,I\) and a ceiling \(|C|\le V_0<\infty\), without any diameter bound. Suppose normalized counterexamples have opposed-projection norms tending to zero. Hölder gives \(\int |U_j|^{2+4/n}\ge V_0^{-2/n}\). On each unit lattice cube \(Q\) the Gagliardo–Nirenberg inequality gives
\[
 \int_Q |U_j|^{2+4/n}\le C_n
 \left(\int_Q|U_j|^2\right)^{2/n}
 \int_Q(|\nabla U_j|^2+|U_j|^2).
\]
For example, extend from the cube by reflection to a larger cube and a fixed cutoff, then apply the whole-space inequality there. Summing over the cubes gives one with a uniform positive lower bound on its mass. Translate that cube to the origin, absorbing the constant translation phase into \(\alpha_j\). After extraction \(k_j,d_j,e^{i\alpha_j}\) converge and a weak \(H^1\), strong local \(L^2\) limit \(V\) is nonzero. It still has zero-divergence current, bounded amplitude and \(\Re(\bar p V)\ge0\) almost everywhere.

Mass can escape to infinity, so one needs the energy estimate with this limit's own norm. For each smooth real compactly supported \(\chi\), testing with \(\chi^2U_j\) gives
\[
 \int|\nabla(\chi U_j)|^2
 = k_j^2\int|\chi U_j|^2+\int|\nabla\chi|^2 |U_j|^2.
\]
Weak lower semicontinuity and local strong convergence give the upper bound on the limiting energy with \(j\) removed. Using cutoffs equal to one on \(B_R\) and zero outside \(B_{2R}\), with gradient \(O(1/R)\), gives \(\|\nabla V\|_2^2\le k^2\|V\|_2^2\).

The hemisphere argument also holds for this possibly unboundedly supported limit. Use the bounded corrected argument \(\arg(\bar p V)\) alone in the divergence test, with the amplitude and spatial cutoffs. Since \(J\in L^1\cap L^2\), one may first remove the spatial cutoff and then the amplitude cutoff to get \(\int |J|^2/|V|^2=\int kd\cdot J\), with value zero assigned on \(V=0\). Testing against \((kd\cdot x)\chi_R\) gives \(\int kd\cdot J=0\), since the omitted term is bounded by a constant times the \(L^1\) tail of \(J\). Each nonzero interval on a line again has length at most \(\pi/k\), and invariance under a transverse translation direction is impossible for a nonzero global \(L^2\) function. The resulting strict energy inequality is a contradiction. This gives a uniform opposed-projection norm \(m>0\). In converting it to a volume lower bound one may take \(c=m/(2\sqrt{V_0})\), since each original mode is supported on at most that volume.

## Why the planar unit-threshold estimate needs geometric scale

At \(k=1\) and for any integer \(N\ge3\), take \(b^2=3/(4N^2-1)\), \(a=\sqrt{1-b^2}\), and the rectangle \(R_N=(0,2\pi/a)\times(0,\pi/b)\). Its Dirichlet modes
\[
 f=\sin(ax)\sin(by),\qquad g=\sin(ax/2)\sin(Nby)
\]
share eigenvalue one, since \(a^2+b^2=a^2/4+N^2b^2=1\). These span the whole double eigenspace: for longitudinal index \(m\ge3\) the energy already exceeds one, and for each of \(m=1,2\) only the displayed transverse index works. The two have only finitely many common zeros in the interior, all on the midline \(x=\pi/a\), and their gradients are independent there. Thus for every \(t>0\), \(U_t=t(if+tg)\) has a single connected nonzero chamber with genuine interior vortices and zero values on its entire closed rectangular wall.

Take \(p=e^{ix}\). As \(t\downarrow0\), the indicator of \(|U_t-p|>1\) tends almost everywhere on \(R_N\) to that of \(\sin x\sin(ax)<0\): divide \(|U_t-p|^2-1\) by \(2t\), obtaining the limit \(-f\sin x\). The real zero lines have area zero. The two negative intervals have total width \(3\pi(1/a-1)\), since \(2\pi/a<3\pi\). The limiting area is therefore
\[
       \frac{3\pi^2}{b}(1/a-1)=\frac{3\pi^2 b}{a(1+a)}\longrightarrow0
       \quad(N\longrightarrow\infty).
\]
Consequently the local Dirichlet, multiplicity and winding conditions allow the superunit area to tend to zero at a fixed frequency when chamber area grows. Both eigenfunctions are entire Helmholtz modes. Realizing these local traces as those of a sound-soft obstacle under the prescribed traveling incidence is a separate exterior Cauchy condition.

## Consequences for the original single wave

For the actual incident carrier take \(\alpha=0\) and the prescribed \(d\). On the opposed-phase set, \(|U-p|\ge 1-\Re(\bar pU)>1+c\|U\|_{L^2(C)}\). If all the bounded chambers of a candidate \(D\) lie in \(\Omega\), writing \(b(D)\) for their number and \(w_D\) for its physical scattered wave gives
\[
 b(D)\,v\le |\{x\in\Omega\cap E_D:|w_D(x)|>1\}| .
\]
A value smaller than \(v\) excludes a protruding rival for this candidate. If an entire attainable smooth one-wave list has size \(L\ge2\), a single inclusion-minimal member must spend at least \(v\lceil\log_2 L\rceil\) there, since it has that many disjoint bounded chambers of its own field. The same \(v\) works for all members in the chosen enclosure. The argument uses each candidate's physical continuation inside its chambers. It leaves open whether a second candidate exists for an unrestricted datum. [One candidate carries the comparison path](one-candidate-carries-a-finite-list-path.md) · [Protrusion and bounded chambers](one-chamber-nested-reduction.md)

## Explicit charge as a function of the chamber volume

The later [opposed-volume estimate](unconditional-round/317-opposed-volume.md) improves the exponent on the volume ratio from \(24/(n-1)\) to \(12/(n-1)\) for the volume and total pressure mass in the opposed region. The older estimate below additionally controls the squared negative real projection.

Let \(v_k\) denote the volume of the ball of first Dirichlet eigenvalue \(k^2\). Put \(\beta_n=24/(n-1)\), \(H_n=(e/(2\pi n))^{n/2}\), and \(c_n=H_n^{-1}86436^{-4}[(n-1)n^{-n/(n-1)}]^{12}\). The explicit estimate in the [manuscript, section “Volume where the scattered field exceeds the incident amplitude”](../finite-list/finite_list.tex) gives
\[
 |\{x\in C:\Re(\bar p U)<0\}|\ \ge\ c_n k^{-n}(v_k/|C|)^{\beta_n}.
\]
Changing the sign of the carrier gives the corresponding positive projection. The proof controls the phase-gradient energy by the negative part of the demodulated eigenfunction. Localizing by field phase then concentrates the mode in parallel slabs. The axial Dirichlet cost on those slabs and the Faber–Krahn inequality after stretching the axial coordinate force the displayed deficit. The constants are conservative.

For the prescribed incident carrier, let \(P\) bound the possible superunit scattered-field volume in the hidden region on each entire physical branch. If one candidate carries \(b\) bounded chambers, convexity gives \(k^nP\ge c_n b^{1+\beta_n}(v_k/|H_F|)^{\beta_n}\). Thus a certified upper bound \(k^nP<c_n(v_k/|H_F|)^{\beta_n}\) excludes a second candidate on the original wave. Certifying this bound requires control on all the physical continuations inside the hidden region.
