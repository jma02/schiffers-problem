# A one-sided radius of \(11/(5k)\) for arbitrary three-dimensional sound-soft obstacles

Assume that an admissible three-dimensional sound-soft obstacle fits in a closed ball of radius \(a_{\rm phys}\), with \(ka_{\rm phys}\le 11/5\). Its complex far field for any one prescribed plane wave distinguishes it from every admissible sound-soft competitor. No bound on the competitor and no symmetry of either shape are required.

## Experiment 1. Keep the center of the modal ellipsoid

Set \(k=1\), choose the center of the enclosing ball as the origin, and take \(a=11/5\), including for smaller true obstacles. Write \(r=|x|\), \(\mu=x\cdot d/r\). Use \(Y_{\ell m},p_{\ell m},g_{\ell m},q_\ell\) as in the [modal energy calculation](soft-enclosure-modes.md). That calculation gives
\[
 \sum_{\ell m}(q_\ell+\eta)|g_{\ell m}|^2
 \le \Re\sum_{\ell m}(i-\eta)g_{\ell m}\bar p_{\ell m}.
\]
For each \(\eta\ge0\) making all the denominators positive, the center of this weighted ball is
\[
 c_{\ell m}=\frac{(-i-\eta)p_{\ell m}}{2(q_\ell+\eta)}.
\]
Completing the square gives \(\sum(q_\ell+\eta)|g_{\ell m}-c_{\ell m}|^2\le\sum(q_\ell+\eta)|c_{\ell m}|^2\). Applying the field-evaluation functional and the spherical harmonic addition formula, the rotated total field \(e^{-ir}u\) lies inside a complex disk with center and squared radius
\[
 \begin{split}
 Z_\eta(r,\mu)&=e^{-ir(1-\mu)}
 +\frac{-1+i\eta}{2r}\sum_{\ell=0}^\infty W_\ell p_\ell(i/r)P_\ell(\mu),\\
 T_\eta(r)&=\frac{1+\eta^2}{4}
 \left(\sum_\ell W_\ell\right)\left(\sum_\ell W_\ell|h_\ell(r)|^2\right),
 \qquad W_\ell=\frac{2\ell+1}{q_\ell+\eta}.
 \end{split}
\]
Here \(p_\ell(s)=\sum_{j=0}^\ell (\ell+j)!s^j/[2^j j!(\ell-j)!]\) and \(i^\ell h_\ell(r)=-ie^{ir}p_\ell(i/r)/r\). Field evaluation only uses the ordinary Cauchy–Schwarz inequality on the centered ball. Every physical field lies in every disk simultaneously. Therefore a single \(\eta\) with \(|Z_\eta|^2>T_\eta\) at a point excludes a total-field zero there.

**What worked.** The complex center depends on the angle between \(x\) and the incident direction. The resulting guaranteed zero-free region extends further inward transverse to the incidence axis than in the forward direction.

**What went wrong with the first search.** A spherical cutoff loses this directional gain. Shifting the sphere also couples its transverse and forward reach. An independently adjustable radius and axial interval give a better spectral enclosure.

## Experiment 2. Certify the unbounded complement of a cylinder

Put \(z=x\cdot d\), \(\rho=|x-zd|\) and let
\[
 \mathcal C=\{\rho<4,\quad -35/8<z<13/2\}.
\]
The [interval certificate](recentered_certificate.py) proves \(u\ne0\) everywhere in \(\mathbb R^3\setminus\mathcal C\). The following details describe the inequalities it checks.

For \(r\ge14\), the uncentered weighted Cauchy–Schwarz bound with \(\eta=9/4\) gives \(|w|^2<1\), using monotonicity of \(|h_\ell(r)|^2\) in \(r\). All \(r<4\) lie in the open cylinder. For \(4\le r\le14\), start with dyadic rectangles of widths \(1/16\) and \(1/128\) in the \((r,\mu)\) plane. Discard only those entirely inside the open cylinder. Test the remaining boxes using the displayed disk inequality, with outward-rounded bounds for real and imaginary parts. Bisect both dimensions in boxes that remain. The centers use orders \(0\) through \(15\). Set \(L=16\), \(m_\ell=-n_\ell(a)\), \(c_\ell=(2\ell+1)j_\ell(a)/m_\ell\) for \(\ell\ge L\). For all tested \(\eta\), the omitted contributions to the two radius sums are bounded by
\[
 U=2c_L,\qquad V=8c_L|h_L(4)|^2.
\]
Indeed, the rational check gives \(m_2/m_1>2/a\), \(m_3/m_2>3/a\). The recurrence then gives \(m_{\ell+1}/m_\ell\ge(\ell+1)/a\) for \(\ell\ge3\) since \(\ell^2\ge a^2\). With \(f=1-a^2/[2(2L+3)]\), the alternating regular series bounds give \(c_{\ell+1}/c_\ell\le a^2/[(2L+1)(L+1)f]<1/2\) for \(\ell\ge L\). The three-term recurrence and monotonicity of \(|h_\ell(4)|\) in order give the ratio bound \(2a^2(1/4+1/(2L+1))^2/f<7/8\) for \(c_\ell|h_\ell(4)|^2\). Both monotonicities follow from the positive finite polynomial for \(r^2|h_\ell(r)|^2\) in the [modal energy calculation](soft-enclosure-modes.md).

Since \(|P_\ell|\le1\), Cauchy–Schwarz gives a uniform error \(\sqrt{(1+\eta^2)UV}/2<2^{-24}=\epsilon\) for the truncated center. The code proves that a lower bound for the squared norm of that center exceeds \(T_\eta+\epsilon(1+T_\eta)+\epsilon^2\). This suffices since \(2\sqrt{T_\eta}\le1+T_\eta\). The weights are enclosed by exact rational Taylor bounds before conversion to binary64. Every coefficient of \(p_0,\ldots,p_{15}\) is an exactly representable integer, with maximum \(29!!<2^{53}\). The larger coefficients of the polynomial for the squared modulus are rounded in both directions. Arithmetic operations on boxes are rounded outward with checked trigonometric Taylor remainders. The finite sums, tails and grid constitute an interval proof under IEEE binary64 arithmetic with gradual underflow.

| Subdivision level | Boxes intersecting the exterior test | Boxes requiring subdivision |
|---|---:|---:|
| 0 | 37,520 | 321 |
| 1 | 1,108 | 129 |
| 2 | 349 | 20 |
| 3 | 58 | 0 |

**What worked.** A different admissible \(\eta\) can exclude zero on each box, and the angular bounds are uniform on complete boxes. The last row certifies every possible angle and radial distance. The [floating-point survey](recentered_search.py) was used only to select the cylinder.

**Where the estimate loses information.** Each disk constrains a single field value. Its extremizing outgoing coefficients depend on the observation point. A physical obstacle must produce the same coefficients at every point of its boundary.

## Experiment 3. Use the third eigenvalue of the deduced cylinder

Every matching obstacle lies in \(\mathcal C\). Otherwise maximize \(z\), \(-z\), or \(\rho\) over its compact closure, choosing a violated inequality. From the maximizing point the corresponding axial or outward transverse ray reaches infinity in the common exterior. Indeed, it immediately exceeds the rival's maximum and remains outside \(\mathcal C\), while the true obstacle lies strictly inside \(\mathcal C\). Rellich uniqueness and continuity force the true total field to vanish at that point, contradicting Experiment 2.

The cylinder has length \(H=87/8\). Its Dirichlet eigenvalues with multiplicity are
\[
 \left(\frac{j_{|m|,s}}4\right)^2+\left(\frac{n\pi}{H}\right)^2,\qquad
 m\in\mathbb Z,\quad n,s\ge1,
\]
where \(j_{\nu,s}\) are the positive zeros of the ordinary \(J_\nu\). At most two eigenvalues are \(\le1\). The bounds \(j_{0,1}>2.4\), \(j_{1,1}>3.83\) and \(\pi>3.1415\) give
\[
 (3.83/4)^2+(\pi/H)^2>1,\qquad
 (2.4/4)^2+(3\pi/H)^2>1 .
\]
Furthermore \(j_{0,2}>j_{-1/2,2}=3\pi/2>4\). The lower bounds on the first two roots follow from rational alternating series giving \(J_0(2.4)>0\) and \(J_1(3.83)>0\); both arguments lie below the corresponding second zero by the same order monotonicity. Only \((m,s,n)=(0,1,1),(0,1,2)\) can remain below the threshold. Thus \(\lambda_3(\mathcal C)>1\).

For distinct matching obstacles choose a bounded connected discrepancy component \(Q\). Its Dirichlet eigenspace at \(1\) contains the independent real and imaginary parts of a total field. Its ground-state eigenvalue is strictly below \(1\) by simplicity, so \(\lambda_3(Q)\le1\). The connected exterior of the closed cylinder belongs to the unbounded common exterior, and both obstacle closures are strictly inside the cylinder. Consequently \(Q\subset\mathcal C\). Domain monotonicity gives the contradiction \(\lambda_3(Q)\ge\lambda_3(\mathcal C)>1\). The component, independence and trace arguments are given in the [discrepancy calculation](phase.md).

**What worked.** The slight positive axial contribution raises the first angular-order-one eigenvalue above the prescribed energy. The finite length also keeps the third axial mode above that energy.

**Where comparison with the classical result needs care.** The comparison class in Colton–Sleeman and Gintides comes with a common enclosing ball. Ikehata's review, §1.1, explains this prior information and uses it in the discrepancy inclusion. The cylinder in this experiment is deduced using only the ball containing the first candidate. No claim about priority or the optimal one-sided radius is made. [Ikehata, §1.1](https://arxiv.org/pdf/1912.05139)

## Experiment 4. Could a direction-dependent volume bound improve the cylinder?

For each direction we estimated the largest radius at which all the tested complex disks still permit zero. This gives a star-shaped test container. A volume below \(8\pi^4/3\simeq259.76\) would directly exclude the two opposite-sign nodal domains of a real discrepancy eigenfunction by Faber–Krahn. A floating-point survey at \(a=2.2\) used radial distances \(3.7\) to \(14\) at 321 equally spaced values, 401 equally spaced cosines, modal degrees through 12 and 45 geometrically spaced admissible multipliers. Filling all inner radii through \(3.7\) gave an estimated volume \(433.1\).

**What worked.** The radial survey exhibits the price of enclosing all possible outer boundary points by their radial hull.

**What went wrong.** The sampled volume already greatly exceeds the two-nodal-domain threshold on the same example where the cylinder succeeds. The spectrum of the directional enclosure contains useful information beyond its volume. This survey is diagnostic and supplies no bound used in the theorem.
