# A shared monopole and the two real trace inequalities

The [proof at electrical radius 17/8](179-radius.md) encloses each supporting wall point using necessary inequalities on the outgoing coefficients of one physical traveling wave. Those coefficients are identical at every such point. Two further exact constraints retain some of this shared information. The numerical test below concerns \(kR=2.15\). The later [two-phase proof](182-real-jets.md) certifies this radius using the phase inequalities derived here.

## Native energy in a real harmonic basis

Scale to \(k=1\). Place the true obstacle strictly inside a circle of radius \(a<j_{0,1}\). Use \(1,\sqrt{2}\cos n\theta,\sqrt{2}\sin n\theta\) as a real orthonormal basis for normalized angular measure. Index its members by \(j\), with order \(n=n(j)\), and write \(J=J_n(a)\), \(H=H_n^{(1)}(a)\), \(s_j=Y_n(a)/J_n(a)\). The incident and outgoing coefficients are \(a_j\) and \(b_j\) in the regular and outgoing radial bases. In the direction \(e_1\), \(a_0=1\), the positive cosine coefficients are \(\sqrt{2}i^n\), and the sine coefficients vanish. In particular \(b_0\) is the complex outgoing monopole with the origin fixed.

For each real \(\phi\), put \(u=\Re(e^{i\phi}U)\), extended by zero through the material. The regular Helmholtz extension of its trace minimizes the shifted Dirichlet energy at fixed trace because the enclosing disk has first eigenvalue above one. Green's identity therefore gives
\[
 \int_{r=a}u\,\big(\partial_r u-\Lambda_{\rm disk}u\big)\,ds\ge0,
 \qquad (\Lambda_{\rm disk})_j=J_n'(a)/J_n(a).
\]
Both traces are those of the native physical wave. For \(e^{i\phi}b_j=x_j+iy_j\), \(e^{i\phi}a_j=A_j+iI_j\), the pressure coefficient is \(J(A_j+x_j-s_jy_j)\). The coefficient of \(a(\partial_r u-\Lambda_{\rm disk}u)\) is \(-2y_j/(\pi J)\) by the Bessel Wronskian. Multiplication and orthogonality give the first of the following inequalities. Applying it at \(\phi+\pi/2\) gives the second.
\[
 D_\phi=\sum_j[-s_jy_j^2+(A_j+x_j)y_j]\le0,\qquad
 D_{\phi+\pi/2}=\sum_j[-s_jx_j^2-(I_j+y_j)x_j]\le0.              \tag{1}
\]
The common harmless angular factor has been suppressed. [Filled-disk energy comparison](../quantitative-trace.md) · [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2)

All phase choices in (1) are equivalently one complex-moment inequality,
\[
 Q+|C|\le0,\qquad
 Q=\sum_j\big(-s_j|b_j|^2+\Im(\bar a_j b_j)\big),\quad
 C=\sum_j\big((s_j-i)b_j^2-i a_j b_j\big).                         \tag{2}
\]
Indeed \(D_\phi+D_{\phi+\pi/2}=Q\), and their difference is \(\Re(e^{2i\phi} C)\). The unweighted complex energy test uses only \(Q\le0\). Summability follows from the native trace and derivative on a free circle, or from smooth data on a slightly smaller circle for a strict native enclosure. For a physical diagnostic, at \(a=2.15\) forty translated disks of varied radii and center directions gave a largest \(Q+|C|\) of approximately \(-0.05140\). The maximum absolute optical residual in (3) was \(3.1\cdot 10^{-15}\). These checks used sampled circular traces and cosine/sine orders through 53.

Outgoing flux supplies the additional exact equality
\[
 \sum_j\big(|b_j|^2+\Re(\bar a_j b_j)\big)=0.                      \tag{3}
\]
For a direct normalization check, the total incoming and outgoing radial coefficients are \(a_j/2\) and \(a_j/2+b_j\); the difference of their squared moduli gives (3), term by term. Summing the cross terms is legitimate for a plane because the physical scattered coefficients decay at a free circle.

One way to use (1) with (3) is to add \((1-\eta)D_\phi+(1+\eta)D_{\phi+\pi/2}\) and \(\lambda\) times the optical identity, where \(|\eta|\le1\). With \(z_j=(x_j,y_j)^t\) this gives
\[
 \sum_j(z_j^t M_jz_j+L_j^t z_j)\le0,
 \quad M_j=\begin{pmatrix}
 \lambda-s_j(1+\eta)&-\eta\\ -\eta&\lambda-s_j(1-\eta)
 \end{pmatrix},\quad
 L_j=\binom{\lambda A_j-(1+\eta)I_j}{\lambda I_j+(1-\eta)A_j}.   \tag{4}
\]
If all \(M_j\) are positive definite, completing the squares gives centers \(-M_j^{-1}L_j/2\) and squared radius \(\sum_j L_j^tM_j^{-1}L_j/4\) in the real energy metric. For fixed \(|\eta|<1\), the smallest eigenvalue is \(\lambda-s_j-|\eta|\sqrt{s_j^2+1}\), positive and growing for all sufficiently large orders. Finite low-order positivity and all-order tails remain necessary for an interval implementation. When \(\eta=0\) this recovers the scalar complex ball at multiplier \(\lambda\).

## A physical coefficient common to the whole enclosure

Consider first the scalar ball. Let \(t_j=\lambda-s_j\), \(q_j=1/t_j\) and \(c_j=-(\lambda+i)q_j a_j/2\) on the positive rows. Adding (3) to the summed phase inequality gives the raw form
\[
 \sum_j\big(t_j|b_j|^2+\Re((\lambda-i)\bar a_j b_j)\big)\le0 .   \tag{5}
\]
Suppose the shared monopole satisfies \(|b_0-b|\le\epsilon\), and let \(\mu\ge0\). Add \(\mu(|b_0-b|^2-\epsilon^2)\le0\) to (5). Each \(j\ne0\) retains its old weight and center. If \(t_0+\mu>0\), the monopole has weight and center
\[
 q'_0=(t_0+\mu)^{-1},\qquad
 c'_0=q'_0\big(\mu b-(\lambda+i)/2\big).
\]
The total new squared radius is
\[
 B'=\frac{1+\lambda^2}{4}\sum_{j\ne0}q_j |a_j|^2
       +\mu\epsilon^2-\mu |b|^2+\frac{|c'_0|^2}{q'_0}.             \tag{6}
\]
A negative radius excludes the bin. If the original positive scalar ball was available with squared radius \(B\), the same expression is \(B+\mu\epsilon^2-\mu|b-c_0|^2/(1+\mu q_0)\). Formula (6) also admits multipliers with \(t_0\le0\) provided the added term repairs that one weight and all remaining weights are positive. For an exactly fixed monopole one may substitute directly into (5) and remove the row. This permits every multiplier for which the other rows stay positive, even \(\lambda=s_0\). These arguments retain the optical equality through the arbitrary choice of \(\lambda\).

A proposed uniform enclosure proof can cover the feasible monopoles by finitely many bins. A fixed physical experiment occupies a single bin at all of its supporting contacts. The multipliers, test functionals, and resulting enclosing polygon can depend on that bin. A square bin of side \(w\) is contained in a complex disk of radius \(w/\sqrt{2}\). A positive scalar row gives the preliminary necessary bound \(|b_0-c_0|^2\le q_0 B\), so finitely many such bins suffice for a trial cover. If every retained bin proves its own full set of supporting-wall exclusions and an upper index of two for its polygon, the prescribed plane identifies the obstacle.

## Pilot at electrical radius 2.15

In a floating-point pilot, bins of side \(0.5\) left weak enclosures around monopoles near \(-1-0.25i\). A finer test used almost fixed monopoles at 35 locations, 320 angles, radial step \(0.055\) and the first 20 positive and negative orders. It tested both axial normals and upper slopes \(-5/16,5/16,-7/16,3/16,-1/2,-3/8,0,1/4\), allowing multipliers down to zero when the non-monopole weights were positive. For each tested normal the largest surviving sampled support was increased by a padding times the length of the normal, then rounded up to units of \(1/128\). The resulting polygons were passed to the exact weighted spectral checker on a grid of width \(1/8\).

| Nearly fixed monopole | Spectral count bound with padding 0.025 | With padding 0.040 |
|---|---:|---:|
| \(-1.30-0.15i\) | 2 | 3 |
| \(-1.30-0.40i\) | 2 | 3 |
| \(-1.15-0.40i\) | 2 | 3 |
| \(-1.00-0.15i\) | 2 | 2 |
| \(-1.15-0.15i\) | 2 | 2 |

The spectral statements hold for the entered polygons. The sampled supporting positions and padding do not prove that those polygons contain the rival, and the tested monopoles cover only part of the allowed range. Completing the shared-monopole approach would require a continuous wall exclusion over both physical polar cells and a covering of the full shared-coefficient range. The separate-phase restriction (2) can be used even without a monopole bin. [Verified spectral checker](178-cut-cells.py) · [Completed two-phase proof](182-real-jets.md)
