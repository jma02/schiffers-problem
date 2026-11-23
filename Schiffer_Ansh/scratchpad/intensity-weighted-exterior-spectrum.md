# One-column intensity and the exact count of bounded nonzero components

Let \(D\) be an admissible bounded \(C^2\) sound-soft obstacle in \(\mathbb R^n\), \(n\ge2\), with connected exterior. Use one physical plane wave at \(k>0\), and write \(H=|U|^2\) for its total near-field intensity. Choose \(R\) enclosing \(D\) such that \(H>0\) outside and on \(\partial B_R\). Uniform outgoing decay supplies such a radius. Put \(\Omega=B_R\setminus D\). All test functions below satisfy Dirichlet conditions on the entire boundary of \(\Omega\).

For each \(\varepsilon>0\) consider the ordinary uniformly elliptic weighted Dirichlet eigenproblem
\[
 -\operatorname{div}\big((H+\varepsilon)^2\nabla z\big)
       =\Lambda (H+\varepsilon)z,\qquad z\in H^1_0(\Omega).
\]
The coefficients use **only the values of \(H\)**. Their definition uses neither \(\nabla H\) nor the location of any interior zero. A full complex far-field column determines the native exterior solution and hence \(H\). A far-field magnitude alone is a different datum.

**Theorem.** The native set \(\{x\in E_D:U(x)\ne0\}\) is connected if and only if, for some dyadic \(\varepsilon>0\),
\[
 \Lambda_1(\varepsilon)>2k^2\varepsilon.
\]
More generally, let \(s\) be the number of bounded components of this set. For every sufficiently small \(\varepsilon>0\) precisely \(s\) weighted eigenvalues, counted with multiplicity, are below \(2k^2\varepsilon\); the remaining eigenvalues are strictly above. For every positive \(\varepsilon\) the number below the threshold is an upper bound for \(s\).

## A compact-resolvent limit

Let \(N=2|\nabla U|^2=\Delta H+2k^2H\) on the physical exterior. For the proof only, define on \(H^1_0(\Omega)\)
\[
 Q_\varepsilon(v)=\int_\Omega|\nabla v|^2+
          \left(\frac{N}{H+\varepsilon}-2k^2\right)|v|^2.
\]
The weight \(N\) is bounded up to the \(C^2\) wall. All forms are bounded below by the Dirichlet form minus \(2k^2\|v\|^2\). They increase as \(\varepsilon\downarrow0\). Their limit is the closed form \(Q_0\) with potential \(N/H-2k^2\) and finite potential integral. The nodal set has zero Lebesgue measure by interior analyticity. Smooth test functions supported away from that set are dense in \(L^2(\Omega)\), and the form domain embeds compactly into \(L^2\).

Each ordered eigenvalue of \(Q_\varepsilon\) increases to that of \(Q_0\). For a direct proof, use min-max for the upper comparison and take the first \(j\) normalized eigenfunctions along \(\varepsilon_l\downarrow0\). Their gradients are uniformly bounded. Rellich compactness preserves orthonormality in the limit. For any fixed \(\delta>0\), weak lower semicontinuity of \(Q_\delta\) on their limit span puts its Rayleigh quotients below \(\lim_l\lambda_j(Q_{\varepsilon_l})\). Taking \(\delta\downarrow0\) and applying min-max gives the reverse comparison.

Integration by parts, first on smooth tests and then by density, gives the exact identity
\[
 Q_\varepsilon(v)
   =\int_\Omega (H+\varepsilon)^2
        \left|\nabla\frac{v}{H+\varepsilon}\right|^2
       -2k^2\int_\Omega\frac{\varepsilon}{H+\varepsilon}|v|^2.
\]
The last integral tends to zero for each fixed \(v\) since \(H>0\) almost everywhere. Thus \(Q_0\ge0\). If \(Q_0(v)=0\), Fatou's lemma on every compact subset of \(\{H>0\}\) gives \(\nabla(v/H)=0\) there. The ratio is constant on each connected nonzero component. The exterior component's constant must be zero, since \(H>0\) on the outer sphere and \(v\in H^1_0(\Omega)\).

Conversely, for every bounded component \(C\) the zero extension \(v_C=H1_C\) belongs to \(H^1_0(\Omega)\). For example, truncate \((H-\eta)_+\) inside \(C\) and let \(\eta\downarrow0\). The support of each truncation stays compactly within \(C\), even if \(C\) touches the physical wall. The potential integral of \(v_C\) is finite, and integration by parts gives
\[
 Q_0(v_C)=\int_C|\nabla H|^2+H\Delta H=0 .
\]
The vectors \(v_C\) have disjoint supports up to null sets. Their number is finite by the finite multiplicity of the zero eigenvalue, or by the Faber–Krahn bound on a nonzero Dirichlet quadrature in each component. They form a basis of the entire kernel by the preceding necessity.

At every \(\varepsilon>0\), subtracting \(Q_0(v_C)=0\) gives
\[
 Q_\varepsilon(v_C)
       =-\varepsilon\int_C N H/(H+\varepsilon)<0.
\]
Indeed a nonzero Helmholtz field cannot be spatially constant on an open component. Each trapped component therefore supplies a strictly negative direction for \(Q_\varepsilon\). Since \(\lambda_{s+1}(Q_0)>0\), all higher eigenvalues are eventually positive. Finally set \(v=(H+\varepsilon)z\) in the exact identity above. Multiplication by \(H+\varepsilon\) is a bounded invertible map on \(H^1_0(\Omega)\), and
\[
 Q_\varepsilon((H+\varepsilon)z)
 =\int_\Omega (H+\varepsilon)^2|\nabla z|^2
       -2k^2\varepsilon\int_\Omega(H+\varepsilon)|z|^2.
\]
Negative index and nullity are preserved under this congruence. This proves both the count and the derivative-free criterion.

## What the finite test gives

One successful parameter certifies that every exterior nonzero point can reach infinity, including for true walls having stationary conormal zeros. In particular any equal-data soft rival must be contained in \(D\). To see this, a protrusion creates a bounded component of the native fluid with native zero trace on its frontier, by equality of the radiating fields on the unbounded common exterior. An interior nonzero point of the room then belongs to a bounded nonzero component. Further arguments are needed to distinguish a strictly contained rival.

If a supplied intensity enclosure has \(|H-\widehat H|\le\eta\), use \(a_-=(\max(0,\widehat H-\eta)+\varepsilon)^2\) for the numerator and \(b_+=\max(0,\widehat H+\eta)+\varepsilon\) for the denominator. A lower weighted eigenvalue bound for \(a_-,b_+\) above \(2k^2\varepsilon\) is already a valid positive certificate. Thus a certificate with strict margin survives small uniform changes of intensity on the known domain. Under small \(C^1\) domain changes the same statement follows by pulling back gradient, Jacobian and weights. If the far exterior is also being varied, its enclosing nonvanishing condition must persist. The threshold theorem supplies existence of a finite \(\varepsilon\), without a universal lower bound for the first successful parameter.

The positions of possible rooms can be recovered as well. For this purpose use a second, still intensity-only, generalized eigenproblem
\[
 \int_\Omega (H+\varepsilon)^2\nabla z\cdot\nabla\bar\varphi
       -2k^2\varepsilon(H+\varepsilon)z\bar\varphi
     =\lambda\int_\Omega (H+\varepsilon)^2 z\bar\varphi .
\]
The map \(v=(H+\varepsilon)z\) is unitary from the displayed mass space to physical \(L^2\), and takes this pencil exactly to \(Q_\varepsilon\). For small \(\varepsilon\) the negative spectral projectors in \(v\) variables converge in operator norm to the kernel projector of \(Q_0\). Indeed their ranks equal the same \(s\); any sequence of normalized orthogonal negative eigenvectors has, after subselection, strong \(L^2\) limits in the kernel by the form-compactness argument, so these limits form an orthonormal basis of the kernel. The limiting integral kernel is
\[
 P_0(x,y)=\sum_C
     \frac{H(x)H(y)1_C(x)1_C(y)}{\int_C H^2}.
\]
It is determined as an \(L^2(\Omega\times\Omega)\) kernel; inside nonzero components the displayed representative is continuous. The positive diagonal density equals the sum of squared normalized component basis functions, obtained in \(L^1\) from the converging finite-rank bases. Thus the limiting projector distinguishes both membership in bounded components and membership of two points in the same component. For any equal-data soft rival the part of \(E_D\) sealed from the common exterior is the closure, relative to \(E_D\) and up to its frontier, of a union of these components. There are at most \(2^s\) possible such unions. Actual rival material inside a sealed region can have further structure.

The count \(s\) is upper semicontinuous in continuous families of physical intensities on a fixed bounded test exterior, including smoothly pulled-back domains and varying positive wavenumber, provided the far-radius condition holds uniformly. At a reference parameter choose a fixed \(\varepsilon\) for which the \((s+1)\)-st weighted eigenvalue lies strictly above threshold. Continuous coefficients and uniformly positive weights preserve this strict inequality locally, giving the upper bound nearby. In particular, on a compact parameter family where every nonzero set is connected, **one common dyadic \(\varepsilon>0\)** and a uniform strict first-eigenvalue margin suffice. A finite cover supplies finitely many working choices; take their minimum and use monotonicity of the congruent Schrödinger forms as \(\varepsilon\) decreases. This applies to a compact set of incidence angles and frequencies without combining their measured columns.

## Numerical count on exact ordinary fields

At \(k=1\) test the disk \(r<7\) on \(U_0=J_0(r)\) and \(U_2=e^{2i\theta}J_2(r)\). These are explicit entire Helmholtz fields. The former has two complete nodal circles inside the test disk, so two nonzero components fail to reach the test boundary. The latter has one complete nodal circle and an isolated stationary zero at the origin, so its correct count is one. Separate the angular modes and count negative pivots of the real radial tridiagonal energy form. No angular order \(m\ge10\) can contribute, since the angular energy alone exceeds the threshold. Three finite-volume grids with 512, 1024 and 2048 radial cells gave identical counts at every displayed parameter. [Numerical experiment](intensity_radial_count_experiment.py)

| \(\varepsilon\) | 5 | 1 | .3 | .1 | .03 | .01 | .003 | .001 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(J_0\) | 19 | 17 | 12 | 8 | 6 | 4 | 2 | 2 |
| \(e^{2i\theta}J_2\) | 19 | 17 | 15 | 5 | 3 | 1 | 1 | 1 |

The large regularizations markedly overcount both cases. The small regularizations recover the correct one and two components, including the stationary vortex case. These are converged floating-point diagnostics, not rigorously enclosed continuum eigenvalues; the compact-resolvent proof above is independent of this computation.

**What worked.** Reweighting the trial functions by \(H+\varepsilon\) yields a bounded, strictly positive mass and conductivity that only use actual intensity samples. The singular limit has compact resolvent and one exact zero eigenfunction per trapped component. **What failed.** The unweighted counting proposal based on the energy \(\int H^2|\nabla z|^2\) and mass \(\int T|z|^2\), \(T=|\nabla U|^2+k^2H\), need not have a gap even at a single ordinary zero. Near a planar simple transverse zero, a cutoff on a radius-\(r\) ball has this quotient of order \(r^2\). The positive \(\varepsilon\) and threshold in the theorem avoid that false obstruction. The companion [polynomial alternative](finite-polynomial-nodal-escape.md) classifies all positive moment witnesses on compact ordinary continuation regions.
