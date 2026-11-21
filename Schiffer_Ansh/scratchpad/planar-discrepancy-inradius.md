# A wavelength-sized disk in every planar soft discrepancy

Let \(D,K\) be admissible bounded planar soft obstacles with the same far field for one prescribed traveling wave at \(k>0\). Let \(G\) be the unbounded common exterior and \(C\) any nonempty component of \(E_D\setminus\overline G\). Suppose the true solid \(D\) has \(m\) components. Then \(C\) contains an open disk of radius strictly larger than

\[
\frac{1}{k\max(2,m+1)}.
\]

For a **connected** true \(D\) the radius is \(1/(2k)\), independent of the size, smoothness scales or number of components of the rival. The conclusion controls the inradius of the actual filled discrepancy. Merely bounding its area allows thin winding regions with no such disk.

## Experiment 1. Bound the topology before estimating the eigenvalue

On the Riemann sphere let \(F=\bar D\cup(\overline G\cup\{\infty\})\). This closed set has at most \(m+1\) connected components. For any component \(C\) of its complement, the complement of \(C\) also has at most \(m+1\) components. Indeed each other complementary domain has connected closure in the complement of \(C\) meeting \(F\). Each point of that closure lies in a connected component containing part of \(F\), and each of the finitely many connected components of \(F\) belongs to exactly one component of the complement of \(C\). This proof accommodates nonsmooth walls of the filled discrepancy and infinitely many complementary domains.

The two real phases of the true total field on \(C\) are independent Dirichlet eigenfunctions in \(H^1_0(C)\) at \(k^2\). Continuity, zero trace and positive/negative truncation suffice even on a rough discrepancy. Their dependence would propagate to the physical exterior and contradict the traveling incidence at infinity. Positivity and simplicity of the ground state of the connected \(C\) give \(\lambda_1(C)<k^2\). Osserman's inradius inequality for any planar domain of finite connectivity \(q\) gives \(\lambda_1(C)\ge \min(1/4,1/q^2)/r_C^2\). These two inequalities prove the result, including strictness. If \(m=1\) and \(\bar D\) meets \(\bar G\), the same argument shows \(C\) is simply connected. For larger \(m\), Croke's stronger dependence on \(q\) improves the radius to \(1/(k\sqrt{2(m+1)})\). [Discrepancy eigenfunctions](ambiguity.md) · [Osserman, Theorems 7–8, p. 440](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1978.1/ICM1978.1.ocr.pdf#page=440) · [Connectivity convention and the Osserman and Croke bounds, §1.2](https://arxiv.org/pdf/2301.08017#page=3)

Consequently any two distinct connected equal-data obstacles whose joint exterior is connected obey \(k\,d_H(\bar D,\bar K)>1/2\). In this case each discrepancy on either side is contained in the closure of the other solid, so the center of its disk has distance greater than \(1/(2k)\) to its own side's obstacle. Arbitrary nonconvex walls are allowed. With disconnected common exterior the disk can instead lie inside a trapped component exterior to **both** solids. Two smooth thin C-shaped almost closed rings with narrow gaps on opposite sides illustrate the obstruction: their filled union encloses the entire middle even as their Hausdorff distance tends to zero. No equal-data claim is made for these rings.

More intrinsically, let \(A\) be the unbounded nonzero component of the true exterior field; it is determined by continuation from the datum. Every matching rival avoids \(A\) and \(A\subset G\). Fix an enclosing disk outside which the physical field has modulus bounded below and in which any possible rival lies. If an accessible set of paths or mesh points in \(A\), together with \(\bar D\), comes within \(1/(2k)\) of every point in this disk, then no true-side discrepancy exists for connected \(D\). Otherwise its inscribed open disk misses **both** the true solid and the accessible mesh. Thus every rival is contained in \(D\). One nonanalytic true wall germ excludes every strictly smaller rival as well. This is a finite test whenever a finite mesh with certified paths and a covering-radius estimate is supplied. The mesh must cover the entire possible exterior discrepancy, including a remote separate rival component. Access to an arbitrarily thin collar of the true wall alone would not suffice. [Intrinsic nonzero enclosure and nonanalyticity test](connected-field-review.md)

**What worked.** Discrepancy connectivity is controlled by the components of the obstacle whose **own** field supplies the eigenfunctions and by one connected exterior. A rival with many small components has no effect on this count when the true solid is connected. **Where it stops.** A rival strictly inside a true solid with an analytic wall does not create a true-side discrepancy. The test then needs information from the other side or another mechanism.

## Experiment 2. A conformal metric test with nonconstant room width

For a connected true solid let \(\Phi\) be its exterior Riemann coordinate and \(f=\Phi^{-1}\). For \(v\in H^1_0(C)\) extend by zero on \(E_D\) and write \(u(s,\theta)=v(f(e^{s+i\theta}))\), \(s>0\). Conformal invariance of energy followed by the one-dimensional Hardy inequality in \(s\) gives

\[
\int_C|\nabla v|^2\ \ge\ \frac14\int_C
       \frac{|\Phi'(z)|^2}{|\Phi(z)|^2\log^2|\Phi(z)|}|v(z)|^2\,dz.
\]

One may first test with smooth compactly supported functions in \(C\) and pass by density and Fatou. Thus every nonempty discrepancy contains a point where \(2k|\Phi|\log|\Phi|>|\Phi'|\), by applying this bound to its first eigenfunction and using \(\lambda_1(C)<k^2\). This version retains the distortion of the actual conformal chart.

One can use both endpoints of each radial interval. For a fixed \(\theta\), let \((a,b)\) run through the components of \(\{s:f(e^{s+i\theta})\in C\}\). At a point \(a<s<b\), the sharp norm of evaluation on \(H^1_0(a,b)\) with energy norm is \(\sqrt{(s-a)(b-s)/(b-a)}\), by the piecewise-linear Dirichlet Green kernel. Put

\[
L(C)=\sup_{\theta,(a,b)}
 \int_a^b\frac{(s-a)(b-s)}{b-a}\,|e^{s+i\theta}f'(e^{s+i\theta})|^2\,ds .
\]

The evaluation bound, integrated against the metric weight on every fiber and summed over \(\theta\), gives \(\|v\|^2\le L(C)\int_C|\nabla v|^2\). Smooth compactly supported tests and closure again avoid any slicing regularity hypothesis. Therefore \(k^2L(C)>1\) for every hidden discrepancy. An enclosing open set can upper-bound \(L(C)\), since enlarging a fiber interval increases its positive diagonal Green kernel. This test can distinguish a narrow conformal channel from a chamber compressed to a thin log-radius range by a very large conformal metric.

**What worked.** The metric weight explains why the conformal modulus alone cannot bound the physical eigenvalue. **Where it stops.** Spectral widths provide a wavelength scale. No fixed positive-width region stays subwavelength at arbitrarily large \(k\).
