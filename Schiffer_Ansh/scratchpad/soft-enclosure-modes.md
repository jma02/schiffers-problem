# A single wave identifies every three-dimensional soft obstacle in a ball of radius \(1.65/k\)

In \(\mathbb R^3\) let one admissible sound-soft obstacle fit in a ball of radius \(a_{\rm phys}\). If \(k a_{\rm phys}\le33/20\), its single-wave complex far field determines it among all admissible sound-soft competitors. The shape, components and starting extent of the competitor are unrestricted. If the true obstacle is invariant under rotations about its incidence axis and its enclosing ball is centered on that axis, the sufficient bound is \(k a_{\rm phys}\le15/8\).

## Experiment 1. Use the incident field itself as a variational test

Translate and rescale so \(k=1\), the enclosing sphere is centered at zero, and the incident field is \(I=e^{ix\cdot d}\) after a constant phase change. Let \(a\) be its dimensionless enclosing radius. The scattered part \(w\) extends as \(-I\) through the obstacle with matching trace, giving \(w\in H^1(B_a)\). Its outgoing continuation outside \(B_a\) has spherical expansion
\[
 w=\sum_{\ell,m}g_{\ell m}h_\ell(r)Y_{\ell m}(\hat x),\qquad
 I=\sum_{\ell,m}p_{\ell m}j_\ell(r)Y_{\ell m}(\hat x),\qquad
 p_{\ell m}=4\pi i^\ell\overline{Y_{\ell m}(d)}.
\]
Here \(Y_{\ell m}\) are orthonormal for ordinary surface measure on the unit sphere, \(h_\ell=j_\ell+i n_\ell\), and \(n_\ell\) denotes the spherical Bessel function of the second kind. The outgoing radial derivative on \(\partial B_a\) is \(T w\). For the form
\[
A(w,z)=\int_{B_a}(\nabla w\cdot\nabla\bar z-w\bar z)-\int_{\partial B_a}(Tw)\bar z,
\]
the second integral being a trace pairing, the test \(w+I\) has zero trace on the obstacle and vanishes in its interior. Hence \(A(w,w)=A(w,-I)\). Integrating the latter expression against the entire incident solution and using \(h_\ell'j_\ell-h_\ell j_\ell'=i/a^2\) gives
\[
A(w,w)=i\sum_{\ell,m}g_{\ell m}\overline{p_{\ell m}},\qquad
\Im A(w,w)=-\sum_{\ell,m}|g_{\ell m}|^2 .
\tag{1}
\]
The second equality uses \(\Im(h_\ell'\bar h_\ell)=1/a^2\).

Take \(a<\pi\). Among functions with the same trace as \(w\) on the outer sphere the regular interior Helmholtz extension minimizes \(\int_{B_a}(|\nabla z|^2-|z|^2)\): subtraction of the extension leaves a zero-trace function of nonnegative energy because the first Dirichlet eigenvalue of the ball is \(\pi^2/a^2>1\). No interior conditions on the obstacle are imposed in this lower bound. The interior multiplier on each angular order is \(j_\ell'(a)/j_\ell(a)\). Subtracting the real part of the outgoing multiplier yields
\[
\Re A(w,w)\ \ge\ \sum_{\ell,m}q_\ell |g_{\ell m}|^2,\qquad
q_\ell=-n_\ell(a)/j_\ell(a).
\tag{2}
\]
Indeed the coefficient before \(|g_{\ell m}|^2\) is \(a^2[(j_\ell'/j_\ell)|h_\ell|^2-\Re(h_\ell'\bar h_\ell)]=-n_\ell/j_\ell\). This identity uses no sign assumption on \(q_0\). The trace expression for each summand follows first for finite harmonic sums, with full series obtained by continuity of the two Dirichlet-to-Neumann maps on \(H^{1/2}\). Alternatively the regular interior energy formula follows directly by spherical expansion and the variational argument. If the closed obstacle touches \(\partial B_a\), one can initially take a slightly larger enclosing radius and pass to \(a\). Equivalently the test \(w+I\) has zero obstacle trace even at a contact; testing the global weak outgoing equation with an outer radial cutoff gives (1).

Choose \(\eta\ge0\) such that \(q_\ell+\eta>0\) for all \(\ell\). From (1) and (2),
\[
\sum_{\ell,m}(q_\ell+\eta)|g_{\ell m}|^2
\le \Re\bigg[(i-\eta)\sum_{\ell,m}g_{\ell m}\overline{p_{\ell m}}\bigg].
\]
Two weighted Cauchy–Schwarz inequalities and the spherical addition theorem now give, at every \(|x|\ge R>a\),
\[
 |w(x)|^2\le (1+\eta^2)
 \left[\sum_{\ell\ge0}\frac{2\ell+1}{q_\ell+\eta}\right]
 \left[\sum_{\ell\ge0}\frac{(2\ell+1)|h_\ell(R)|^2}{q_\ell+\eta}\right].
\tag{3}
\]
For the first inequality, cancel the square root of the left side from \(\big|\sum g\bar p\big|\le(\sum(q+\eta)|g|^2)^{1/2}(\sum|p|^2/(q+\eta))^{1/2}\). For the second use this bound against the evaluation coefficients \(h_\ell(|x|)Y_{\ell m}(\hat x)\). The addition theorem gives \(\sum_m|Y_{\ell m}(\omega)|^2=(2\ell+1)/(4\pi)\), canceling the two \(4\pi\) factors. Each \(|h_\ell|\) decreases radially by the finite positive-coefficient formula below. The series in (3) converge as also verified below.

**What worked.** The test turns the forcing into an exact far-field inner product. Minimizing the interior energy bounds the outgoing coefficients individually by angular order. Retaining the imaginary part permits radii beyond \(\pi/2\), where the zeroth weight changes sign.

**Where it stops.** At \(a=\pi\) this minimization reaches the first Dirichlet eigenvalue of the enclosing ball. Below it, the bound (3) can already exceed one.

## Experiment 2. Check two strict enclosures with rational arithmetic

For each row of the table take the fixed enclosing radius shown, even if the true obstacle fits in a smaller ball. The [exact arithmetic check](soft_enclosure_check.py) establishes the following strictly rounded upper bounds. No sampling of shapes, incidences or observation angles is used.

| \(a\) | \(R\) | \(\eta\) | Upper bound on \(\sup_{|x|\ge R}|w(x)|\) |
|---|---|---|---|
| \(33/20\) | \(89/20\) | \(9/8\) | \(0.996\) |
| \(15/8\) | \(57/10\) | \(7/5\) | \(0.998\) |

Here are the tail estimates used by the check. Write \(m_\ell=-n_\ell(a)\). For both rows \(m_0<0,\ m_1>0,\ m_2/m_1>2/a\), directly from sine and cosine. The recurrence \(m_{\ell+1}/m_\ell=(2\ell+1)/a-m_{\ell-1}/m_\ell\) gives \(m_{\ell+1}/m_\ell\ge(\ell+1)/a\) inductively for \(\ell\ge2\), since \(\ell\ge a\). The regular series is bounded above by \(a^\ell/(2\ell+1)!!\) and below by this leading term times \(1-a^2/[2(2\ell+3)]>0\). These alternating bounds give
\[
\frac{j_{\ell+1}(a)}{j_\ell(a)}
\le \frac{a}{(2\ell+3)(1-a^2/[2(2\ell+3)])}.
\]
For \(\ell\ge10\) majorize \((2\ell+1)/(q_\ell+\eta)\) by \(c_\ell=(2\ell+1)j_\ell/m_\ell\). Its successive ratio is at most
\[
\frac{a^2}{(2\ell+1)(\ell+1)(1-a^2/[2(2\ell+3)])}<1/2.
\]
For the second sum use \(b_\ell=c_\ell|h_\ell(R)|^2\). The finite expansion \(R^2|h_\ell(R)|^2=\sum_{j=0}^\ell d_j R^{-2j}\), \(d_0=1\),
\[
d_{j+1}=d_j\,\frac{(2j+1)(\ell(\ell+1)-j(j+1))}{2(j+1)}
\]
shows that \(|h_\ell(R)|\) increases with angular order. This formula follows from the spherical radial equation applied to the squared modulus, as in the [original energy proof](one_sided_small.md). Hence the three-term recurrence gives \(|h_{\ell+1}(R)/h_\ell(R)|\le(2\ell+1)/R+1\). Therefore for every \(\ell\ge10\)
\[
b_{\ell+1}/b_\ell
\le \frac{2a^2(1/R+1/21)^2}{1-a^2/46}<3/5
\]
in both rows (also by combining the larger \(a\) and smaller \(R\)). The omitted tails are at most \(2c_{10}\) and \(5b_{10}/2\). The finite coefficients through degree ten are evaluated with rational arithmetic, bounding \(\sin a,\cos a\) by degree-39 Taylor polynomials with remainder \(a^{40}/40!\), and \(j_\ell(a)\) by two consecutive alternating partial sums. The script checks all denominator signs, both strict bounds (3), and the Bessel zero comparisons used below. At the indicated endpoints the computed rational upper bounds on the *squared* amplitudes are less than \(0.990445\) and \(0.995388\), respectively.

Since \(|I|=1\), any equal-data obstacle must lie strictly inside \(B_R\): its farthest point otherwise has zero total field, reached from infinity through the common exterior on the radial ray. For the first row the third Dirichlet eigenvalue in the ball is \(j_{3/2,1}^2/R^2>1\). For the second row the third axially invariant eigenvalue is \(j_{5/2,1}^2/R^2>1\). The script checks \(j_1(89/20)>0,\ j_2(57/10)>0\) for spherical Bessel functions; these locate \(R\) below the respective first roots because \(R<2\pi\), each second root exceeds \(2\pi\) by interlacing, and \(j_\ell\) starts positive. In the first row apply the two independent real Dirichlet discrepancy eigenfunctions and a lower ground state, as in [the phase experiment](phase.md). In the second row apply the [invariant-sector proof](invariant-enclosure.md) together with the forced rotational symmetry of every rival. This proves both asserted one-wave results.

**What worked.** The two numerical inequalities certify every outgoing field compatible with the variational identities. The radial bound allows the competitor to start with arbitrary size and topology.

**Where it stops.** The two Cauchy–Schwarz estimates discard phase information and can overestimate the largest possible field of a physical obstacle. The thresholds are sufficient and have not been optimized.

## Experiment 3. An explicit shape-independent radius in two dimensions

In the plane, a single prescribed wave determines an arbitrary sound-soft obstacle that lies in a disk of radius \(9/(10k)\), against every admissible competitor. If both candidates are symmetric across the same incidence-parallel line, the sufficient true radius increases to \(21/(20k)\) with the true enclosing disk centered on that line.

In (1) and (2) use the circle basis \(e^{in\theta}/\sqrt{2\pi}\), the regular radial function \(J_{|n|}\), and \(h_n=H^{(1)}_{|n|}\). The Wronskian and the circle boundary measure multiply all three expressions in those identities by the common factor \(2/\pi\), which cancels. Formula (3) becomes the same expression with \(q_n=-Y_n(a)/J_n(a)\), every \(2\ell+1\) replaced by \(\epsilon_n\) where \(\epsilon_0=1,\ \epsilon_n=2\) for \(n>0\), and Hankel functions now cylindrical. Here \(n\) runs through the nonnegative integers after combining the equal weights of opposite azimuthal indices. The two radii \(a\) used below satisfy \(a<2<j_{0,1}\), as can also be seen from the alternating \(J_0\) series on \((0,2]\). Nicholson's integral makes \(|H_n^{(1)}(r)|^2\) decreasing in \(r\) and increasing in \(n\), since its positive integrand is proportional to \(K_0(2r\sinh t)\cosh(2nt)\). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

| \(a\) | \(R\) | \(\eta\) | Upper bound on \(\sup_{|x|\ge R}|w(x)|^2\) |
|---|---|---|---|
| \(9/10\) | \(19/5\) | \(3/2\) | \(0.954\) |
| \(21/20\) | \(51/10\) | \(17/10\) | \(0.977\) |

For the finite evaluations the [planar rational certificate](soft_disk_enclosure_check.py) uses the regular Bessel power series and
\[
\frac{\pi}2Y_0(x)=(\log(x/2)+\gamma)J_0(x)
+\sum_{m\ge1}(-1)^{m+1} H_m (x^2/4)^m/(m!)^2
\]
where \(H_m\) are the harmonic numbers. The identity \(Y_1=-Y_0'\) and the three-term recurrence give the remaining orders. The finite sums use consecutive partial sums. Terms of every series used, including the differentiated harmonic-number series, decrease in absolute value from index 20 onwards since \(x\le5.1\) and the ratio has a squared factorial denominator. The code brackets \(\pi\) by Machin's identity, logs by the arctanh series, and \(\gamma\) by the elementary integral bounds on the difference of a harmonic sum and a logarithm. [Bessel series](https://dlmf.nist.gov/10.8.E2)

For the tails put \(m_n=-Y_n(a)\). The evaluations give \(m_0<0<m_1\), so \(m_2/m_1>2/a\). The recurrence implies \(m_{n+1}/m_n\ge n/a\) for \(n\ge2\): using \(m_n/m_{n-1}\ge(n-1)/a\) suffices since \(n(n-1)\ge a^2\). For \(n\ge8\) bound \(\epsilon_n/(q_n+\eta)\) above by \(c_n=2J_n(a)/m_n\). The first two terms of the regular \(J_n\) series yield
\[
\frac{c_{n+1}}{c_n}\le\frac{a^2}{2n(n+1)(1-a^2/[4(n+1)])}.
\]
The recurrence and monotonicity in order give \(|h_{n+1}(R)/h_n(R)|\le 2n/R+1\), hence the corresponding ratio for \(c_n|h_n(R)|^2\) is bounded by \(2a^2(1/R+1/16)^2/(1-a^2/36)<1/2\). Both tails are therefore bounded by twice their first majorant terms.

The certificate also verifies \(J_1(19/5)>0\) and \(J_2(51/10)>0\), in each case below the second positive root because \(j_{1,2},j_{2,2}>j_{1/2,2}=2\pi\). The first-row ordinary and second-row invariant third eigenvalues exceed one. Farthest-point confinement followed by their respective min–max arguments proves the planar results.

**What worked.** Retaining the imaginary part of the outgoing boundary form handles the sign of the logarithmic monopole in the planar case. The tests use exact rational enclosures for all logarithmic and Bessel inputs.

**Where it stops.** Unlike rotations around an axis in three dimensions, a single planar reflection is a disconnected group. The larger planar threshold assumes both candidates possess the mirror symmetry.
