# A \(1/64\) increase at the third enclosing-disk eigenvalue

Take \(D=f(\mathbb D)\), \(f(t)=t+t^2/4+t^3/48\), \(R=61/48\), and \(B=B_R(0)\). Let \(E\Subset D\) be the binary reflection limit set of the power oval, as in the [compulsory material theorem](compulsory-cantor-spectral-gap.md). Every admissible matching rival at any one prescribed wave contains \(E\). With Dirichlet eigenvalues counted with multiplicity,
\[
  \lambda_3(B\setminus E)>\frac{j_{1,1}^2}{R^2}+\frac1{64}.
\]
This is an absolute gain in **squared wavenumber** over the third eigenvalue of the comparison disk. A [rational checker](cubic_enclosure_gap_check.py) verifies all numerical margins below and prints \(c_x>0.06390904\) and a spectral gain greater than \(0.01579266\). The printed decimals abbreviate strict rational lower bounds in the script.

## Separation and the Dirichlet trace

The centers of the two primary reflection disks besides the unit disk are \(u_\pm=-6\pm2\sqrt3\,i\), hence \(|u_\pm|=4\sqrt3\). Let \(S_u(t)=u+1/\overline{t-u}\) and \(T_\pm=S_0S_{u_\pm}\). For \(|t|\le1\), \(|S_u(t)-u|\le h=(4\sqrt3-1)^{-1}\). The exact distance formula for inversion gives
\[
 |T_\pm(t)-u_\pm/48|\le h/[4\sqrt3(4\sqrt3-h)]<1/180.
\]
Every parameter limit point consequently has \(|t|<.15\). Since \(|f(t)-t|\le .15^2/4+.15^3/48\), every physical mark satisfies \(|z|<.156\), \(|\Re z|>.113\), \(|\Im z|>.05\). Both signs of the imaginary part occur and conjugation exchanges the two first symbols. First-level parameter images are separated by \(4\sqrt3/48-2/180>.133\). On \(|t|\le.15\) the lower distance ratio of \(f\) is at least \(1-.15/2-.15^2/16>.92\), by integrating its derivative along the segment. Each intermediate inversion divides pairwise distance by a product of two distances less than 8 from its center. Thus each common symbol reduces distance by a factor of at most \(8^4\). Two distinct physical marks whose codes first differ after \(q\) symbols are at distance greater than \(.12\,8^{-4q}\).

Give each length-\(q\) cylinder the deterministic mass \(2^{-q}\). For each fixed code the set of codes first differing from it after \(q\) symbols has mass \(2^{-q-1}\). The positive Dirichlet Green kernel in \(B\) for \(-\Delta\) is \((2\pi)^{-1}\log(|R^2-z\bar w|/(R|z-w|))\). As \(R+.156^2/R<1.30\) and \(\sum q2^{-q-1}=1\), this proves
\[
  \sup_{z\in E}\int_E G_B(z,w)\,d\mu(w)
  \le \frac{\log(1.30/.12)+4\log8}{2\pi}<1.72.
\]
Schur's test bounds the \(L^2(\mu)\)-operator norm of this positive symmetric kernel by the same number. The Dirichlet Green potential energy identity for bounded densities against this finite-energy measure and duality now give
\(\|v\|_{L^2(\mu)}^2\le1.72\|\nabla v\|_{L^2(B)}^2\). Approximation gives the estimate on \(H^1_0(B)\). In particular \(H^1_0(B\setminus E)\) functions extended by zero have zero \(L^2(\mu)\) trace. This uses no random incidence, shape or obstacle model.

## The horizontal dipole determines index three

The disk ground state is simple. Its next two modes are the first angular dipole doublet at \(\lambda=j^2/R^2\), \(j=j_{1,1}\). The next distinct level is \(j_{2,1}^2/R^2\). To see the order without a table, first zeros increase with angular order by the radial variational principle. At \(j_{0,2}\), \(J_2=2J_1/x<0\) by interlacing of \(J_0,J_1\), hence \(j_{2,1}<j_{0,2}\). Interlacing of \(J_1,J_2\) gives \(j_{2,1}<j_{1,2}\). The checker uses the defining rational alternating Bessel series to place the two first roots in \((3.83,3.84)\) and \((5.13,5.14)\), respectively. No later zero can occur in either bracket. For \(n\ge1\), the transformed radial solution \(w=\sqrt{x}J_n(x)\) has potential \((n^2-1/4)/x^2>0\) at unit energy. The first zero interval starting at zero and all consecutive zero intervals have length greater than \(\pi\) by integration by parts and the interval Poincaré inequality. Thus its second zero exceeds \(2\pi\). It follows that \(9<\lambda<9.2\) and \(g=\lambda_4(B)-\lambda>7.1\).

Write \(\phi_x=N J_1(jr/R)\Re z/r\) for the unit horizontal dipole. The radial Bessel norm identity gives \(N^2=2/(\pi R^2J_2(j)^2)\). Parseval for the Fourier expansion of \(e^{ij\sin\theta}\) and the Bessel recurrence at \(J_1(j)=0\) give
\[
 \frac{1}{J_2(j)^2}\ge 3+2(4/j)^2+2(24/j^2-1)^2
                    +2(192/j^3-12/j)^2>6 .
\]
These terms keep orders \(0,\pm2,\pm3,\pm4,\pm5\), using \(J_0(j)=-J_2(j)\). On \(E\), \(x=jr/R<.48\), so \(J_1(x)\ge x/2-x^3/16>.485x\). Therefore
\[
 c_x=\|\phi_x\|_{L^2(\mu)}^2
 >\frac{12}{\pi R^2}(.485)^2\,9\,(.113)^2>\frac1{16}.
\]

In the span of the first **three** modes of \(B\setminus E\) take a unit \(v\) orthogonal in \(L^2(B)\) to both the free disk ground mode and the vertical disk dipole. There are two scalar conditions. On extension by zero write \(v=a\phi_x+w\), where \(w\) lies in the spectral subspace at and above \(\lambda+g\). Set \(\eta=\|\nabla v\|_2^2-\lambda\), so \(\|w\|_2^2\le\eta/g\) and \(\|\nabla w\|_2^2\le(1+\lambda/g)\eta\). The trace of \(w\) on \(E\) equals \(-a\phi_x\), giving
\[
 c_x(1-\eta/g)\ \le\ 1.72(1+\lambda/g)\eta,\qquad
 \lambda_3(B\setminus E)-\lambda \ge\eta
 \ge\frac{c_x g}{c_x+1.72(g+\lambda)}
 >\frac{7.1}{1+16(1.72)(7.1+9.2)}>\frac1{64}.
\]
The original \(1/40000\) estimate with an all-orientation dipole Gram bound follows as well. Conjugation symmetry makes its off-diagonal entry zero. The two diagonal entries use \((.113)^2\) and \((.05)^2\); even the smaller exceeds \(1/3000\) after multiplication by the displayed normalization and Bessel factors. That smaller bound can also be used for the **second** constrained level by imposing only orthogonality to the disk ground state. The stronger horizontal estimate at index three needs no symmetry of the measure.

## Which scattering chambers the disk controls

For two distinct matching admissible obstacles in \(\overline B\), the usual bounded difference chamber \(W\) lies in \(B\), since the filled union is contained in the closed disk. Choose it as a connected fluid component in one obstacle's exterior. Both real traveling-wave phases are Dirichlet eigenfunctions there, independent by continuation in that exterior. The ground state on the connected chamber is simple, so \(\lambda_3(W)\le k^2\). Both obstacles contain \(E\); in particular \(W\subset B\setminus E\). This excludes every enclosed competitor for \(k^2\le j^2/R^2+1/64\), including the printed endpoint. At the abstract threshold \(\lambda_3(B\setminus E)\) the comparison is also strict. The punctured disk is connected since the Cantor marks lie on a proper arc of a circle and leave a dense set of gaps along that arc. A positive-radius open material ball inside \(B\setminus E\) is missed by \(W\); the material owning \(W\) is regular closed, contains \(E\Subset B\), and \(E\) has empty interior. Equality of the indexed Rayleigh levels would produce an eigenfunction on connected \(B\setminus E\) zero on that ball, contradicting unique continuation.

A protruding rival can extend arbitrarily far beyond the disk and still be excluded if \(\mathbb R^2\setminus(\overline D\cup K)\) is connected and \(\overline D\not\subset K\). In this case any connected component of \(D\setminus K\) is itself a bounded chamber. The physical rival field vanishes on its \(K\)-boundary and all its true-wall boundary, since the joint exterior is connected and the physical fields agree there. Thus this chamber is already in \(B\setminus E\). For strictly buried rivals the contained-rival argument also always applies. A general enclosing rival or a protruding rival that traps joint pockets can require a chamber extending beyond \(B\). The numerical estimate alone supplies no enclosure for it.

**What worked.** A single controlled dipole suffices at the top of the angular doublet, and the geometry places every mark far enough from its nodal diameter to certify the \(1/64\) increase. **Where the experiment stops.** This numerical increase compares with the enclosing disk. An explicit third-level increase relative to the actual cubic domain would need a separate quantitative estimate for that domain; the [strict abstract result](compulsory-cantor-spectral-gap.md) already gives a positive increase there.
