# An exact double eigenvalue within the computed 13-owner insertion

Take the [stored tuned insertion](counterexample_peripheral_exact_doublet_candidate.json). Treat all numbers in its wall array as their exact printed decimals. Write the radial wall in the dimensionless variable $s=k|x|$ as $s_*(t)=j+h(t)$ where $j=j_{1,1}$ and $h$ is the stated real Fourier polynomial. There is a real correction
\[
   s(t)=s_*(t)+d_0+d_c\cos2t+d_s\sin2t,\qquad
   \sqrt{d_c^2+d_s^2}<10^{-13},\qquad |d_0|<1.244\,10^{-13},
\]
for which $\lambda_2=\lambda_3=1$ in the dimensionless domain. Its physical eigenvalue is exactly the prescribed $k^2$. For $k=12.092744389588$ the Hausdorff displacement of the physical wall is below $1.86\,10^{-14}$.

The JSON was obtained by adjusting only the original degree-five peripheral candidate's three radial coefficients, at indices 0, 2 and 20, by approximately $(1.21327550,\ 1.26063748,\ 3.59623406)\times10^{-9}$ in $s$. Their combined maximum physical displacement was $4.16\times10^{-10}$. [Numerical tuning script](counterexample_peripheral_dipole_tune.py)

## Certified data of one trial field

Let $j_0=3.8317059702075123156$, $a_m=(j_0/2)^{|m|}/|m|!$, and
\[
 F(s,t)=\frac{j_0}{2}\sum_{m=-44}^{44} b_m\,J_{|m|}(s)e^{imt}/a_m .
\]
Use the [stored coefficients](counterexample_peripheral_dipole_trial.json), taking omitted coefficients as zero. This finite sum is an entire Helmholtz solution at wavenumber one. Its order-one term is exactly $J_1(s)e^{it}$. The [rational arithmetic checker](counterexample_peripheral_dipole_certificate.py) verifies the following bounds:
\[
 \|h\|_\infty<0.0035,\quad
 \sup_t|F(s_*(t),t)|<e:=8.1\,10^{-16},\quad
 |\partial_s[F(s,t)-J_1(s)e^{it}]|<0.001
 \quad\left(\left|s/j_0-1\right|\le0.0011\right).
\]
It also checks $|j-j_0|<10^{-18}$, $|J_1'(j)|=|J_0(j)|<0.41$ and $J_3(j)>0.4$. The root interval is tested by the alternating Bessel power series, using the known first positive zero in this neighborhood. For real arguments every integer-order $J_m$ and each of its radial derivatives have modulus at most one by the trigonometric integral representation. [Bessel integral representation](https://dlmf.nist.gov/10.9.E2)

The certificate bounds the whole wall by a Laurent coefficient sum. In the variable $x=s/j_0-1$ it expands each normalized Bessel mode as
\[
  \sum_{a\ge0} \frac{(-j_0^2/4)^a |m|!}{a!(a+|m|)!}(1+x)^{|m|+2a}.
\]
It retains 42 terms in $a$ and 15 Taylor coefficients in $x$. On $|x|=1/5$ the positive majorant is below $2\times10^6$, giving a Cauchy tail bound when the Laurent norm of $x(t)$ is less than $0.001$. Horner evaluation uses integer arithmetic on a $10^{-35}$ grid with explicit bounds for each discarded real and imaginary part. The final trace enclosure, including rational-center replacement, is below $7.963\times10^{-16}$. The nonfundamental radial derivative enclosure is below $0.000537$. These are independent of Fourier sample density.

## Pinning the mean

Write $\rho=10^{-13}$. For each $(d_c,d_s)$ in the closed disk of radius $\rho$, vary $d_0$ until $(\lambda_2+\lambda_3)/2=1$. The mean exists uniquely and depends continuously on the two controls. We give its bound.

On the unmodified tuned wall, each unit real quadrature $f=\Re(e^{-i\varphi}F)$ has trace bounded by $e$. Its $L^2$ norm exceeds $0.9$. Indeed angular orthogonality permits dropping all but the $J_1(s)\cos(t-\varphi)$ term on the circular annulus $1<s<2.3$. Throughout that annulus $J_1(s)\ge s/2-s^3/16>0.35$, and $0.35\sqrt{\pi(2.3^2-1)/2}>0.9$. The harmonic extension $H_f$ of the boundary values has $L^2$ norm at most $7e$ by the maximum principle and the area bound. Thus $w=f-H_f$ has zero Dirichlet trace and $\|(-\Delta-1)w\|_2\le7e$. Projection onto eigenvalues in $[1-9e,1+9e]$ is injective on the two-dimensional space of these corrected quadratures. Otherwise the spectral theorem gives $9e\,\|w\|_2\le7e$ on a nonzero unit combination, contradicting $\|w\|_2>0.9-7e$. These levels can only be the second and third, by enclosing the radial graph between disks of radii $j\pm0.004$ and applying min–max. The disk ground frequency is $j_{0,1}<2.5$ and its fourth frequency is $j_{2,1}>5$. The same isolation holds throughout the small perturbations below.

A uniform radial increase by $30e$ contains the dilation of the base domain by $1+30e/(j+0.004)$, and a radial decrease by $30e$ is contained in the dilation by $1-30e/(j+0.004)$. Dirichlet scaling therefore brackets the target average at these two mean changes. Adding the traceless part of modulus at most $\rho$ only enlarges the bracketing interval to $[-\rho-30e,\rho+30e]$. Strict domain monotonicity, radial nesting and continuity prove the assertion, including $|d_0|\le1.243\rho$.

## A simple second eigenline with a sign change on the control circle

On $d_c+id_s=\rho e^{2i\varphi}$ put $u=t-\varphi$, so the traceless perturbation is $\rho\cos2u$. For the two signs let $\psi_+=\cos u$, $\psi_-=\sin u$, and $\chi_+=\cos3u$, $\chi_-=\sin3u$. Use the exact positive trial wavenumbers
\[
  \kappa_\pm=1-(d_0\pm\rho/2)/j .
\]
Define $F_+=\Re(e^{-i\varphi}F)$, $F_-=\Im(e^{-i\varphi}F)$. The exact Helmholtz trial solutions at $\kappa_\pm$ are
\[
 G_\pm(s,t)=F_\pm(\kappa_\pm s,t)
       -\frac{\rho J'_1(j)}{2J_3(j)}J_3(\kappa_\pm s)\chi_\pm .
\]
For each, the supremum of its Dirichlet residual on the displaced wall is less than $0.019\rho$. To check the constants, write $y=\kappa_\pm s-s_*$ at that wall and $y_0=\rho(\cos2u\mp1/2)$. The exact difference is $(\kappa_\pm-1)(h+d_0+\rho\cos2u)$. Here $|\kappa_\pm-1|<0.456\rho$, $|y-y_0|<0.00161\rho$ and $|y|<1.502\rho$. In the entire radial segment used, the difference between $\partial_s F_\pm$ and $J_1'(j)\psi_\pm$ is less than $0.0046$, using the certified other-mode derivative and $|J_1''|\le1$. Since $\psi_\pm y_0=(\rho/2)\chi_\pm$, the $J_3$ term cancels the leading value. Replacing $J_3(\kappa_\pm s)/J_3(j)$ by one costs less than $0.00351/0.4$ times its coefficient $\rho|J'_1(j)|/2$. The total residual divided by $\rho$ is bounded by
\[
 0.0081+(0.0046)(1.502)+(0.41)(0.00161)
               +(0.41/2)(0.00351/0.4)<0.019 .
\]

Each $G_\pm$ still has $L^2$ norm above $0.9$ by the same order-one annulus test, since $\kappa_\pm$ differs from one by less than $10^{-13}$ and the lower Bessel bound has a strict margin. Subtract its harmonic trace lift of norm at most $7(0.019)\rho$. The resulting zero-trace field has residual at its squared trial wavenumber at most $\kappa_\pm^2\,7(0.019)\rho$. The spectral theorem locates an eigenvalue within $0.15\rho$ of each $\kappa_\pm^2$. The centers of the two intervals differ by more than $0.52\rho$. They are disjoint and the two isolated levels are consequently simple on the control circle, with the plus branch at the lower energy. Moreover the projection of the plus corrected trial onto the second eigenline is nonzero. If it vanished, the spectral distance on the remaining subspace would be at least $(0.52-0.15)\rho$, contradicting the same residual estimate.

As $\varphi$ increases from zero to $\pi$, the corrected plus trial is continuous and changes sign. The domain, mean and $\kappa_+$ return to their initial values. Continuity follows by smooth domain pullback for the trace lift and ordinary spectral projection at a simple isolated eigenvalue. Its nonzero projected vector therefore gives a nonorientable second eigenline on the parameter loop. A globally simple second eigenvalue throughout the disk would give a real line bundle over that disk, whose restriction to the boundary must be orientable. This contradiction supplies the asserted interior doublet. Its mean gives the target energy exactly.

This enclosure concerns the central Dirichlet spectrum. It does not certify equality of the exterior far fields or uniquely locate the spectral root. The printed wall itself is an approximate root, and a true root lies within the stated distances of it.
