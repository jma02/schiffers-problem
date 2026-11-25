# A data-certified gain above the three-dimensional dipole threshold

Normalize the certified measuring sphere to radius one. Write \(k\) for the dimensionless frequency \(k_{\rm phys}R\), \(\alpha=j_{3/2,1}\) and \(\beta=j_{5/2,1}\). Let \(A_F(1)\) be the sum of the absolute spherical-harmonic degree bounds for the *scattered* trace at radius one, as in the [enclosure theorem](soft-fiber-binary-bound.md). Then
\[
        A_F(1)<1,\qquad k\le \alpha+0.0005
\]
imply one-wave uniqueness against every admissible sound-soft rival with any number of components. The additional frequency range uses the measured modal majorant itself. Knowledge only that the candidates lie in the ball supplies the ordinary endpoint \(k\le\alpha\) by strict eigenvalue counting.

## 1. The discrepancy at the endpoint, including gradient concentration

For a colliding pair let \(G\) be its unbounded common exterior. The common Dirichlet trace is zero on its whole frontier. At least one of the connected true exteriors properly contains \(G\), or both solids would coincide. Its enlargement contains a bounded, connected physical nonzero component \(A\subset B_1\setminus G\) with \(\lambda_3^D(A)\le k^2\). This uses regular openness to find an open ball outside \(\bar G\), analytic nontriviality there, and the two independent real phases vanishing on the component boundary. Both real eigenfunctions have \(H^1_0(A)\) zero extensions by positive/negative truncation. The ground eigenvalue is strictly lower. In particular the following estimates on arbitrary open \(A\) require no convergence or regularity assumption on its wall.

In the ball the first eigenvalue is \(\pi^2\), followed by the triple dipole eigenvalue \(\alpha^2\) and the fivefold quadrupole eigenvalue \(\beta^2\). Take \(\alpha\le k<\beta\), and let \(E=B_1\setminus A\). Zero-extend a three-dimensional Dirichlet spectral subspace of \(A\) with Rayleigh quotients at most \(k^2\). Its intersection with the orthogonal complement of the ball ground state has dimension at least two. Projection onto the ball dipole eigenspace is injective there because the orthogonal complement costs at least \(\beta^2>k^2\). Choose two orthonormal projected images \(g_i\), with preimages \(f_i=g_i+h_i\). The \(h_i\) are orthogonal to both lower ball eigenspaces. Rayleigh's bound and eigenfunction orthogonality give
\[
 \|h_i\|^2\le {k^2-\alpha^2\over\beta^2-k^2},\qquad
 \|\nabla h_i\|^2\le {\beta^2(k^2-\alpha^2)\over\beta^2-k^2}.
\]
The \(f_i\) and their weak gradients vanish almost everywhere on \(E\), by zero extension and Sobolev locality. Hence, with \(T=\sum_i|\nabla g_i|^2\),
\[
 \int_E T\le {2\beta^2(k^2-\alpha^2)\over\beta^2-k^2}. \tag{1}
\]

Write \(g_i=w(r)(e_i\cdot x/r)\) with orthonormal \(e_1,e_2\), \(c=\sqrt{3/(2\pi j_2(\alpha)^2)}\), \(w=cj_1(\alpha r)\), and \(d=\alpha\sqrt{3/(8\pi)}\). Here the \(j_\ell\) with an integer subscript denote spherical Bessel functions. Normalization follows by the standard radial integral at a Dirichlet zero, \(\int_0^1j_1(\alpha r)^2r^2\,dr=j_2(\alpha)^2/2\), also obtained by radial integration by parts after differentiating in frequency. In polar angle \(\vartheta\) to the perpendicular line of \(e_1,e_2\),
\[
 T=w'^2\sin^2\vartheta+(w/r)^2(2-\sin^2\vartheta),\qquad w/r\ge d(1-r^2).
\]
For the last inequality use \(j_1(\alpha r)=(\alpha r/3)\prod_{n\ge1}(1-\alpha^2r^2/j_{3/2,n}^2)\). Keep the first factor \(1-r^2\) and evaluate the remaining factors at \(r=1\) for a lower bound. Comparing derivatives there gives the coefficient \(\alpha j_2(\alpha)/2\) of \(r(1-r^2)\). The recurrences give \(j_2(\alpha)=-j_0(\alpha)=1/\sqrt{1+\alpha^2}\). [Bessel product](https://dlmf.nist.gov/10.21.E15)

Take \(t=15/64\). If \(T<d^2t^2\), then \(1-r^2<t\) and \(r>7/8\). Here \(5\pi/4<\alpha r<3\pi/2\), and \(j_1(\alpha r)\ge0\); hence
\[
 w'=c\alpha\{j_0(\alpha r)-2j_1(\alpha r)/(\alpha r)\}\le-c/\sqrt2 .
\]
It follows that \(\sin\vartheta<(d\sqrt2/c)t<0.7t\). The volume where \(T<d^2t^2\) is therefore at most
\[
 {4\pi\over3}[1-(1-t)^{3/2}][1-\sqrt{1-0.49t^2}]<0.019. \tag{2}
\]
The same calculation for every \(0<t\le15/64\) gives a bound \(C t^3\) on this sublevel, uniformly in the orientation of the two dipoles. Combining with (1) proves \(|B_1\setminus A|\to0\) whenever colliding frequencies approach \(\alpha\) from above. Indeed if the missing volume stayed at least \(m>0\), choose a fixed \(t>0\) with \(Ct^3<m/2\) to force \(\int_E T\ge d^2t^2m/2\). The missing volume is \(O((k^2-\alpha^2)^{3/5})\) as a quantitative refinement.

## 2. The measured trace forces at least \(0.2\) exterior volume inside the ball

Put \(Q=G\cap B_1\), \(m=|Q|\), \(U\) the common field, and extend it by zero inside the ball outside \(G\). This extension lies in \(H^1(B_1)\). On compact raw-exterior cutoffs the true field belongs to \(H^1\), its frontier trace is continuously zero, and truncation of the real and imaginary parts gives the zero-extension assertion even when \(\partial G\) is irregular. The modal condition puts each pair strictly inside the sphere, leaving an actual free collar there for that fixed pair. Also \(|U|\le2\) on \(S^2\).

Let \(L=\|U\|_{L^2(Q)}\). The nonnegative function \(v=(|U|-2)_+\) belongs to \(H^1_0(Q)\): approximate by slightly higher thresholds with compact support in \(Q\). The inequality \(-\Delta |U|\le k^2|U|\), tested where \(|U|>2\), gives \(\|\nabla v\|^2\le k^2\int (v+2)v\). Faber–Krahn on \(Q\) now yields, whenever the denominator is positive,
\[
 L\le {2\sqrt m\over 1-k^2(3m/(4\pi))^{2/3}/\pi^2}. \tag{3}
\]

For the Dirichlet energy \(E_1=\int_Q|\nabla U|^2\), taking the real part of the energy identity on \(B_1\) gives
\[
 E_1\le k^2 L^2+\|g\|_{L^2(S^2)}^2/4,\qquad
 g=\partial_r I-\Lambda I,\qquad I=e^{ikd_0\cdot x},
\]
where \(\Lambda\) is the spherical outgoing DtN and \(d_0\) the incidence direction. Indeed \(\partial_rU=\Lambda U+g\), \({\rm Re}\,\Lambda\le-1\) on every harmonic, and completing the square bounds \(-\|U\|^2+\Re\langle U,g\rangle\). The identity on the rough exterior follows by testing the weak equation with the zero-trace truncated field in the interior and using standard Green integration in the free collar. The Wronskian gives
\[
 \|g\|^2/(4\pi)=\sum_{\ell\ge0}(2\ell+1)/|k h_\ell^{(1)}(k)|^2<22\quad (k\le4.5).
\]
For an explicit check, \(|k h_\ell(k)|^2\) is the polynomial in \(k^{-2}\) with positive terms \(a_0=1\), \(a_j/a_{j-1}=(\ell+j)(\ell-j+1)(2j)(2j-1)/(4k^2j^2)\), \(1\le j\le\ell\). Its monotonicity gives \(\Re\Lambda\le-1\); the summands above are largest at \(k=9/2\). Summing the rational terms of degrees \(0\)–\(10\) gives less than \(21.236\); using only the leading polynomial term, each remaining summand is at most \(s_\ell=(2\ell+1)(9/2)^{2\ell}/((2\ell-1)!!)^2\). For \(\ell\ge11\), \(s_{\ell+1}/s_\ell<1/20\), and \(s_{11}<0.000029\). The polynomial follows from the finite half-integer Hankel formula or its three-term recurrence. [Spherical Hankel forms](https://dlmf.nist.gov/10.49)

Finally use the demodulated boundary moment \(B=\int_{S^2}\bar I U\). The absolute harmonic bound and the orthonormal plane-wave coefficients give
\[
 |B|\ge4\pi(1-\sup_\ell|j_\ell(k)|)\ge 4\pi(1-1/\sqrt7)>7.8
\]
for \(\alpha\le k\le4.5\). Indeed \(\sum(2\ell+1)|j_\ell(k)|^2=1\) by the plane-wave addition formula. For \(\ell=0,1,2\) separately, \(|j_0|\le1/k\), \(|j_1|\le k-\alpha<0.01\) by its plane-wave integral derivative bound, and \(|j_2|\le3|j_1|/k+1/k\). All others are at most \(1/\sqrt7\).

The divergence theorem on the full ball with the zero-extended field gives the complementary bound
\[
 |B|=\left|\int_{B_1}\operatorname{div}(x\bar I U)\right|
 \le\sqrt m\bigl\{\sqrt{E_1}+\sqrt{9+k^2}\,L\bigr\}.
\]
If \(m\le0.2\), (3) gives \(L<1.226\), and the energy bound gives \(E_1<100\). The last upper bound is below \(7.45\), a contradiction. Thus the measured condition and a collision would require \(m>0.2\).

## 3. An explicit frequency gain and the compactness audit

Now \(Q\subset E\). Equations (1) and (2) require
\[
 {2\beta^2(k^2-\alpha^2)\over\beta^2-k^2}
       >d^2(15/64)^2(0.2-0.019)>0.0239 .
\]
For \(k\le\alpha+0.0005\), the left side is below \(0.0233\), using \(4.49<\alpha<4.494\), \(5.76<\beta<5.77\) and \(k<4.5\). Even with \(0.00051\) it is below \(0.0237\). These elementary Bessel-zero brackets also follow by evaluating the trigonometric formulas for \(j_1,j_2\) with their first-zero interlacing. This proves the claimed gain. At the stated \(0.0005\) margin one may consequently allow \(A_F(R)\le1\): for nonzero data enlarge the trial radius a sufficiently small amount to get \(A_F(R')<1\) by strict Hankel monotonicity, while keeping \(k_{\rm phys}R'\le\alpha+0.00051\). The zero column distinguishes an empty soft obstacle from every nonempty one. Frequencies \(k\le\alpha\) are covered by the [strict enclosure budget](soft-binary-bound-audit.md).

For the qualitative convergence argument considered independently, \(|G_j\cap B_1|\to0\) is enough for local Dirichlet space Mosco convergence to the exterior of the unit ball. Compactly supported free functions outside the ball give recovery; bounded-energy zero extensions are strongly \(L^2\)-compact on a fixed larger ball and every limit vanishes inside \(B_1\). A zero extension vanishing almost everywhere on this whole smooth ball has the standard exterior zero trace. Uniform bounds on the physical fields do not follow by asserting Mosco convergence alone at a Helmholtz frequency. If one uses this route, normalize a hypothetically unbounded sequence on a fixed larger ball. The outgoing DtN map on its free outer collar and Rellich give a zero radiating homogeneous exterior limit; the interior is zero by the preceding measure estimate. The real energy identity and strong convergence of outer Cauchy data on the fixed collar then contradict the normalization. The explicit proof above bypasses this resolvent limit. The mode \(\beta\) governing the projection is the quadrupole threshold. The individual obstruction \(7|j_3(\alpha)|>1\) in the companion argument uses the *octupole* mode instead; the demodulated test uses all modes together.

**What worked.** The Dirichlet subspace converges in gradient energy as well as in mass. Two normalized dipole gradients can simultaneously be small only near a pair of antipodal boundary points. The measured modal test requires much more of the physical exterior to persist inside the sphere. **Limit.** This explicit margin is sufficient, and no optimality is established. An enclosure without the measured modal inequality does not supply the demodulated moment estimate.

## 4. The limiting-pattern criterion for arbitrary connected enclosures

Let \(\Omega\) be any fixed bounded connected smooth enclosure with connected exterior in dimension \(n\ge2\). For any sequence of distinct same-data soft pairs contained in \(\bar\Omega\) with \(k_j^2\to\lambda_3^D(\Omega)>0\), the data must converge to the full column of the soft solid \(\Omega\) at the limiting frequency and prescribed incidence. Convergence holds in every fixed angular \(C^m\) norm. Consequently any fixed positive measured difference from the calculated reference column, measured in the full norm or by a single fixed receiver, gives a nonzero frequency margin above the spectral threshold for this enclosure. This statement uses a uniform positive difference, and applies to simple third eigenvalues too.

Indeed let \(A_j\) be the bounded nonzero component above. The enclosure subspace strictly below \(\lambda_3^D(\Omega)\) has dimension at most two. Choose a unit member of the three-dimensional zero-extended discrepancy subspace orthogonal to it. Projection onto the \(\lambda_3\)-eigenspace then has an \(H^1\)-small remainder by the next spectral gap, just as in (1). The projections are precompact in their finite-dimensional space, with nonzero unit limits. Any such limit is an interior analytic eigenfunction with zero set of volume zero. Since the approximants vanish outside \(A_j\), convergence in \(L^2\) forces \(|\Omega\setminus A_j|\to0\): otherwise remove \(\{|g|<s\}\) for a fixed sufficiently small \(s\) from a missing set of uniformly positive measure, contradicting convergence to the subsequential limit \(g\). The filled-exterior compactness proof in Section 3 now applies verbatim with a free measuring sphere strictly enclosing \(\Omega\). At that fixed outer sphere interior Helmholtz estimates give strong convergence of the two Cauchy traces after the local \(H^1\) bound, and the layer formula gives every prescribed angular derivative of the far field. The direct soft reference column is continuous in the positive frequency, so one may also compare with the reference at the actual varying frequency.

For a unit ball in any dimension, the absolute-modal condition \(A_F(1)<1\) alone provides the separation required in the limiting argument. At the reference solid its scattered boundary trace is \(-I\). Write \(p_\ell=\|I_\ell\|_2^2/|S^{n-1}|\), \(d_\ell\) for the degree multiplicity. Then \(\sum p_\ell=1\), but \(A_{F_{\rm ball}}(1)=\sum\sqrt{d_\ell p_\ell}>1\). At positive frequency the traveling wave restricted to the sphere occupies more than one degree: a single spherical harmonic has a single parity, while the even and odd parts of the traveling wave are both nonzero. A *finite* partial sum already exceeds one. Each of its modal coefficients on the trial sphere is obtained continuously from the far field at the varying positive frequency. Thus convergence of the far columns to the ball is incompatible with the strict measured bound in every dimension, with an \(n\)-dependent positive margin above \(j_{n/2,1}\). No angular majorant needs to be continuous in the full far-field norm; its witnessing finite partial sum is continuous.
