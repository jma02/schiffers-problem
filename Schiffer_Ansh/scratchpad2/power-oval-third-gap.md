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

## Experiment 4. The order of the third-level shift as the fixed set shrinks

Now let \(b\) vary and write \(D_b,E_b\) for the same normalized cubic and its same two-letter Cantor subset. There are matching explicit lower and upper orders:
\[
 \frac{1}{5000 b^2\log b}
 <\lambda_3(D_b\setminus E_b)-\lambda_3(D_b)
 <\frac{500000}{b^2\log b}\qquad(\log b\ge1000).
\]
The lower bound holds already for \(b\ge10^5\). The same upper and lower bounds hold when \(E_b\) is replaced by the **entire closed physical set of reflection marks and all their accumulation points**.

For the lower bound use the estimates in Experiments 1–3 with \(\epsilon=1/b\). They hold throughout \(0<\epsilon\le10^{-5}\), with the final uniform same-sign floor weakened to \(\epsilon/20\) since \((1/4-12\epsilon^2)(.4)-4000\epsilon>1/20\). The child measure energy is bounded by
\[
    (2\pi)^{-1}\log(2.01\cdot 10^5 b^9)<2\log b.
\]
Substitution into the last min–max quotient gives the asserted lower constant, using \(.2/400=.0005\).

For the upper bound both child cylinders lie inside the balls of radii \(3\epsilon^3\) about \(X_\pm\). These balls have disjoint concentric enlargements of radius \(.1\epsilon\). Take \(\eta=0\) on the small balls, \(1\) outside the enlarged balls and logarithmically linear on each intermediate annulus. Then
\[
        \int|\nabla\eta|^2={4\pi\over\log(1/(30\epsilon^2))}
                      \le {4\pi\over\log b}.
\]
Cutting off any smooth host eigenfunction by \(\eta\) provides an admissible \(H_0^1(D_b\setminus E_b)\) trial: the compact support cylinders lie strictly inside the small balls by the strict estimates to their centers.

These same balls contain every infinite-word limit on the physical plane. Apply a deck rotation about \(-b\) to arrange that its first letter is \(S_0\), without changing its physical image under \(f\). The next letter is \(S_i,\ i=1,2\). The tail after these two letters starts in a disk \(B_j\) with \(j\ne i\), so \(|S_i(\mathrm{tail})-u_i|\le1/(\sqrt3 b-1)<\epsilon\), whether or not \(j=0\). This is exactly the estimate that put the binary cylinders in the two small balls in Experiment 1. The same holds for every word of length at least two, including the case of an empty tail at infinity. The projected one-letter marks all coincide with the primary mark \(c=0\). This single point has zero planar \(H^1\) capacity. Multiplying the three-dimensional trial space by cutoffs vanishing near that point and tending to one in \(H^1\) preserves the limiting Rayleigh bound, or one may use quasi-everywhere Dirichlet traces directly. Thus the cutoffs work for the entire closed projected mark set, and the lower bound still follows from its binary subset.

Let \(\varphi_1,\varphi_2,\varphi_3\) be a real orthonormal host eigenbasis at its first three levels. The first satisfies \(|\varphi_1|\le10\) by the same disk Green estimate. The dipole estimates in Experiment 2 apply to each of \(\varphi_2,\varphi_3\) because both frequencies are in the disk sandwich. In addition \(|A|<25\) for each: on \(|X|\le1/4\), \(2J_1(k_0|X|)/(k_0|X|)>.8\), and \(\|A\cdot X\|_{L^2(B_{1/4})}^2=\pi|A|^2/(4\cdot4^4)\); the dipole's norm is at most one by angular orthogonality. The same geometric series for the other orders gives \(|w|<4B\) also for \(|X|\le2\epsilon\). Hence throughout the cutoff support \(\{1-\eta>0\}\) both dipole-cluster eigenfunctions have absolute value at most \(76\epsilon\).

Take a normalized real trial \(u=\sum_{j=1}^3 c_j\varphi_j\) and let \(d_0=(c_2^2+c_3^2)^{1/2}\). Denote the host operator by \(H\) and its levels by \(\lambda_i\). On the cutoff support,
\[
    |u|\le 10|c_1|+120\epsilon d_0=:P,\qquad
    |(\lambda_3-H)u|\le15P,\qquad
    P^2\le200c_1^2+28800\epsilon^2d_0^2 .
\]
Integrating by parts and adding and subtracting the full host integral gives
\[
\begin{split}
 \int|\nabla(\eta u)|^2-\lambda_3\|\eta u\|_2^2
 &=-\sum_{j=1}^3(\lambda_3-\lambda_j)c_j^2
   +\int(1-\eta^2)u(\lambda_3-H)u+\int u^2|\nabla\eta|^2\\
 &\le-(\lambda_3-\lambda_1)c_1^2+
        (\epsilon^2+13/\log b)(200c_1^2+28800\epsilon^2d_0^2).
\end{split}
\]
The cutoff area is \(2\pi(.1\epsilon)^2\) and \(15(2\pi)(.1)^2<1\). Here \(\lambda_3-\lambda_1>5\) by the lower disk dipole bound and the inner disk radial trial \(1-r^2/R^2\), whose quotient is \(6/R^2<7\). If \(\log b\ge1000\), the parenthesis is below \(14/\log b\), so the \(c_1^2\) contribution is negative and the remainder is at most \(403200\epsilon^2/\log b\). The lost \(L^2\)-mass is at most \(2\pi(.1\epsilon)^2P^2<.01\), uniformly on the unit sphere of the trial space. Multiplication by \(\eta\) thus preserves its dimension three. The Rayleigh principle proves the stated upper bound.

**What worked.** The two separated core locations force a dipole amplitude proportional to \(1/b\). The two logarithmic cutoff costs and the two cylinder energies show that the resulting squared-amplitude divided by \(\log b\) is the correct order, even for the complete closed set of measured reflection marks. **Limit.** The upper bound concerns the spectral effect of that forced material set. It does not construct a matching obstacle.
