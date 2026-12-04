# A numerical third-level gain from the two forced reflection cylinders

Fix \(b=10^6,\ \epsilon=1/b,\ m=3,\ c=0,\ a=1/(3b^2)\) in the polynomial power oval. Thus
\[
               D=f(\mathbb D),\qquad f(t)=t+\epsilon t^2+\epsilon^2t^3/3 .
\]
Let \(E\Subset D\) be the closed Cantor set forced into every rival in the [capacity construction](power-oval-capacitary-spectrum.md), with the same two first-level cylinders. Then
\[
                  \lambda_3(D\setminus E)-\lambda_3(D)>10^{-17}.
\]
In particular all properly contained sound-soft rivals of any geometric complexity are excluded through \(k=\sqrt{\lambda_3(D)}+10^{-18}\), for any one prescribed traveling incidence. The result quantifies the spectral effect of this fixed forced set. The cubic is close to a disk; stronger unrestricted scattering ranges in near-disk classes are already known.

## Experiment 1. Translate the first-order displacement away

Use physical coordinates \(X=z-\epsilon\), put \(h=3\epsilon^2,\ R=1-h\), and center balls at \(X=0\). On \(|t|=1\), \(t+\epsilon(t^2-1)=t(1+2i\epsilon\sin\theta)\). The cubic remainder has modulus \(\epsilon^2/3\), hence the entire rim lies between radii \(1-h,1+h\). Its interior contains \(X=0\), by the argument principle or the small boundary perturbation of \(t\). Thus \(B_R\subset D\subset B_{1+h}\) in the translated coordinates. Write \(j=j_{1,1}\in(3.80,3.84)\), the first positive zero of \(J_1\). The two disk dipoles and domain monotonicity put \(k_0=\sqrt{\lambda_3(D)}\) in \([j/(1+h),j/(1-h)]\), and \(k_0 R\in[3.79,3.85]\). In particular \(\lambda_3(D)<15\). In the enclosing square of side \(2.01\) the fourth eigenvalue is \(8\pi^2/(2.01)^2>19\), so \(\lambda_4(D)>19\).

For each of the two reflection cylinders with \(u_\pm=b(-3/2\pm i\sqrt3/2)\), its parameter points are \(t=S_0S_\pm(s)\) with \(|s|<\epsilon\). This follows from \(|s|\le1/(\sqrt3 b-1)\) in the parent Cantor set. Then \(|S_\pm(s)-u_\pm|<\epsilon\), \(|t-1/\bar u_\pm|\le\epsilon^3\), and \(|f(t)-t|<2\epsilon^3\). The physical cylinder therefore lies within \(3\epsilon^3\) of
\[
       X_\pm=\epsilon\left(-\frac32,\ \pm\frac1{2\sqrt3}\right).
\]
Each supports the deterministic probability measure \(\mu_\pm\) assigning equal mass to its successive subcylinders. Its logarithmic energy satisfies \(\exp(-I(\mu_\pm))\ge L\delta\ell^2\): the extra initial map contributes just one lower distance ratio \(\ell\) before the capacity construction. In the notation there, \(L>.9,\ \delta>1/(10b),\ \ell\ge(3b)^{-4}\), so \(L\delta\ell^2>10^{-59}\). The enclosing-disk Green estimate gives \(\|\mu_\pm\|_{H^{-1}(D)}^2<30\).

**What worked.** The translation leaves only a second-order radial perturbation while the two measured cylinders retain first-order displacements in independent directions. **Limit.** An unshifted disk sandwich would have a first-order boundary error as large as those displacements.

## Experiment 2. A uniform two-cylinder test on the entire third eigenspace

Let \(\varphi\) be any real \(L^2(D)\)-normalized eigenfunction at \(\lambda_3(D)\). The Green function of an enclosing disk of radius \(1+h\) is at most \((2\pi)^{-1}\log(2(1+h)/|X-Y|)\). Its \(L^2(dY)\) norm is at most \((1+h)/\sqrt{2\pi}\), by integration on the ball of radius \(2(1+h)\) about \(X\). Domain monotonicity of the Green function and the eigenvalue equation show \(M=\|\varphi\|_\infty\le \lambda_3(D)(1+h)/\sqrt{2\pi}<10\).

On \(|X|=R\) each point has distance \(s\le2h\) from the nearest boundary point. The oval is convex. Use its supporting tangent line there and let the independent coordinate \(y\ge0\) be distance to that line. The nonnegative strip barrier \(\lambda_3 M y(2.01-y)/2\) majorizes both signs of \(\varphi\), by the comparison principle for the ordinary Poisson equation and the strip containment. Thus the circular trace has uniform bound \(B=1000\epsilon^2\). Moreover the \(L^2\)-norm in \(D\setminus B_R\) is at most \(M\sqrt{4\pi h}<62\epsilon\).

Expand \(\varphi\) into regular polar Fourier–Bessel modes about \(X=0\) in \(B_R\). Let \(w\) be its component of orders different from \(1\) in absolute value. At each \(r\le R\) those boundary Fourier coefficients are multiplied by \(J_n(k_0r)/J_n(k_0R)\), \(n=0,2,3,\ldots\). The absolute value of the order-zero factor is at most 3 since \(|J_0(k_0R)|>1/3\). At orders \(n\ge2\) it is at most \(20(r/R)^n\). To see this use \(|J_n(s)|\le(s/2)^n/n!\) from the Poisson integral. For \(n\ge3,\ x=(k_0R)^2/4<3.71\) the alternating denominator series divided by \((k_0R/2)^n/n!\) is at least \(1-x/(n+1)>1/20\). For \(n=2\) it is at least \(1-x/3+x^2/24-x^3/360>1/20\); the polynomial decreases on \([0,3.71]\). The order-zero bound follows from a rational alternating-series enclosure at 3.82 and \(|J_0'|=|J_1|\le1\). The order-two positivity also gives strict decrease of \(J_1(s)/s\) up to 3.85 by differentiation, so testing the opposite signs at 3.80 and 3.84 verifies the index of the first root. [Rational margin and Bessel checker](power_oval_third_gap_check.py)

Parseval with normalized angular measure gives \(\|w\|_{L^2(B_R)}\le20\sqrt\pi\,B<36B\). At \(r\le1.6\epsilon\), summing the geometric bound for the individual Fourier coefficients gives \(|w|\le[3+40(r/R)^2/(1-r/R)]B<4B\). Write the dipole part as
\[
   v(X)=A\cdot X\,\frac{2J_1(k_0|X|)}{k_0|X|},\qquad A\in\mathbb R^2.
\]
Its norm on \(B_R\) is at most \(2|A|\) by the numerator estimate. As \(1\le62\epsilon+36B+2|A|\), it follows that \(|A|>.4\).

One of the two markers satisfies \(|A\cdot X_\pm|\ge\epsilon|A|/4\) since the maximum of the two absolute projections is \(\epsilon(3|A_x|/2+|A_y|/(2\sqrt3))\). In its entire \(3\epsilon^3\) neighborhood,
\[
    |v(X)-A\cdot X_\pm|\le12\epsilon^3|A|,
\]
using \(|X|<1.6\epsilon,\ k_0<3.85\), and \(|2J_1(s)/s-1|\le s^2/8\) for \(s<1\). With \(|w|\le4000\epsilon^2\), the whole selected cylinder has the same sign and \(|\varphi|>\epsilon/16\). Hence \(\max_\pm|\int\varphi\,d\mu_\pm|>\epsilon/16\) uniformly on the unit sphere of the third eigenspace.

**What worked.** The explicit circular expansion removes all angular modes except the two dipoles up to a second-order core error. Two bounded measurements handle any orientation or multiplicity of those dipoles. **Limit.** The constants use a very small fixed cubic coefficient; replacing it by a moderate coefficient would require sharper spectral or boundary bounds.

## Experiment 3. A quantitative min–max step at the third index

Choose any real orthonormal host eigenbasis, including arbitrary orthogonal choices within a repeated block, and let \(\varphi\) be its third element. In the span of the first three eigenfunctions of \(D\setminus E\), choose a real normalized \(u\) orthogonal to the first two host eigenfunctions. Extend it by zero to \(D\) and write \(u=c_0\varphi+v\), with \(v\) orthogonal to the first three host states. If \(g=\lambda_3(D\setminus E)-\lambda_3(D)\), spectral resolution gives
\[
 g\ge(1-\lambda_3/\lambda_4)\|\nabla v\|_2^2,\qquad
 |c_0|^2\ge1-g/(\lambda_4-\lambda_3).
\]
Use the measure \(\mu\) selected for \(\varphi\) in Experiment 2. As its finite Green energy makes it a bounded functional on \(H^1_0(D)\), it annihilates \(u\), whence \(|c_0|p\le\|\mu\|_{H^{-1}}\|\nabla v\|_2\) with \(p=|\int\varphi\,d\mu|>\epsilon/16\). Rearrangement yields
\[
     g\ge\frac{(1-\lambda_3/\lambda_4)p^2}
                    {\|\mu\|_{H^{-1}}^2+p^2/\lambda_4}
       >\frac{.2\,(\epsilon/16)^2}{31}>10^{-17}.
\]
This proves the stated eigenvalue bound. Since \(\sqrt{\lambda_3(D)}<3.85\), the square of \(\sqrt{\lambda_3(D)}+10^{-18}\) stays below \(\lambda_3(D)+10^{-17}\). The chamber and material inequalities in the [parent argument](power-oval-capacitary-spectrum.md) finish the single-wave conclusion.

**What worked.** Orthogonality to two host states leaves just one selected low eigenvector; the fourth-level square bound controls every higher component. **Limit.** This numerical calculation concerns the chosen normalized cubic and the third spectral threshold.
