# An exact exterior zero on the front normal of a strictly convex analytic ellipse

Consider the fixed sound-soft ellipse \(x^2+100y^2<1\), with incident plane wave \(e^{-iky}\). Let \(w_k\) be the outgoing scattered field. At some \(13/4<k<17/4\) and \(25/8<q<103/32\), the total field vanishes at
\[
                  (x,y)=(0,1/10+q/k).
\]
This is the outward specular ray from the front vertex at normal incidence. The example rules out establishing strict-nesting uniqueness at every frequency by zero-freeness of this particular ray. A single exterior point does not furnish a second obstacle.

## Experiment 1. Search over ellipses

The exploratory script [front_ray_search.py](front_ray_search.py) uses interior, confocally distributed point sources. Increasing the least-squares resolution gave \(|w_4(0,0.70152)|\simeq1.021198\) on the ellipse of axial ratio \(10:1\). To find a total-field zero, write \(b=1/10\), \(q=kt\), and set
\[
                  R(k,q)=-w_k(0,b+q/k)e^{i(kb+q)}.
\]
At an exterior zero \(R=1\). Varying \(k\) as well as \(q\) gave opposite signs for each of the two target components on a rectangle's opposite edges. This allowed a rigorous existence test without locating an individual exact zero.

**What worked.** Varying the wavenumber with the ellipse fixed supplied a two-dimensional sign test for a complex equation. **Limitation.** Agreement between least-squares solutions and small residuals at sampled points alone cannot establish signs for the true field on the complete edges.

## Experiment 2. Bound the PDE error over the whole rectangle

Write \(k=15/4+\cos(\phi)/2\). An outgoing comparison field is
\[
 w^a(x,\phi)=\frac i4\sum_{j=1}^{400} c_j(\phi)H_0^{(1)}(k|x-s_j|),
 \qquad c_j(\phi)=\sum_{m=0}^{12}C_{mj}\cos(m\phi).
\]
The binary64 source locations and coefficients returned by the initializer are regarded as exact dyadics. The validation does not rely on the accuracy of the linear solves that selected them. The sums \(A=\sum_{m,j}|C_{mj}|\) and \(A_1=\sum_{m,j}m|C_{mj}|\) passed upper bounds \(69.74\) and \(8.59\). All sources passed a check that they lie strictly inside the confocal ellipse described by \(z=.55w+.45/w\), \(|w|=.935\). The wall corresponds to \(|w|=1\). The support functions of these two ellipses have a difference at least the difference of their semimajor axes, \(1-(.55\cdot.935+.45/.935)>.004\). Indeed the difference of their squared support functions is independent of direction by confocality and the sum of support functions is largest on the major axis. Thus every source is at least .004 from the wall.

On the wall \(y(\theta)=(\cos\theta,b\sin\theta)\) the residual is \(f=w^a(y,\phi)+e^{-ikb\sin\theta}\). The checking program bounds its value by \(1.606\,10^{-11}\) on a \(2048\times128\) product of equispaced nodes. Evenness in \(\phi\) saves half the evaluations. The real Hankel evaluation uses rational Taylor enclosures described below.

For each real \(\phi\), the wall residual extends analytically to the closed strip \(e^{-|\Im\theta|}\ge .94\), with bound \(10^8\). To see this, take \(w=e^{i\theta}\), \(a=.55\), \(a'=.45\). The roots of \(aw^2-s_j w+a'=0\), with \(s_j\) viewed as a complex coordinate, lie inside \(|w|<.935\). At \(s_j=0\) their radii are \(\sqrt{a'/a}\). For \(s_j\) in the contracted ellipse they cannot cross that circle, since the image of the circle is exactly its boundary. Denote the roots by \(r_1,r_2\). The squared distance continues as
\[
 (aw+a'/w-s_j)(a/w+a'w-\bar s_j)
       =a^2\prod_{h=1}^2(1-r_h/w)(1-\bar r_h w).
\]
The resulting periodic \(\log |y-s_j|\), meaning the analytic continuation of the real logarithm, has absolute value below \(|\log a|+2[-\log(1-.935/.94)]<12\). The continued distance times \(k\) has modulus below \(8.78\) by bounding each of the two factors on the left. The absolute \(J_0(z)\) power series is bounded by \(e^{|z|}\). The harmonic-number correction in \(Y_0\) is bounded by \((|z|/2)e^{|z|}\), since \(H_n\le n\). Together these bounds give \(|H_0^{(1)}|<2\cdot10^5\); multiplication by \(A/4<62.5\) and addition of the incident term leave the asserted margin. [Bessel power series](https://dlmf.nist.gov/10.8)

For each real \(\theta\), the positive wall distances belong to \([.004,2]\). In the strip \(|\Im\phi|\le2\), \(\Re k>1.86,\ |k|<5.64,\ .007<|k|\,|y-s_j|<12\). The principal logarithm of \(k|y-s_j|/2\) has modulus below 10 there. The same series and their termwise derivatives bound \(|H_0^{(1)}|<10^7,\ |(H_0^{(1)})'|<10^9\). For example \(\sum n^2 (|z|/2)^{2n}/(n!)^2 = (|z|/2)^2 I_0(|z|)\), and differentiation of the logarithmic factor costs at most \(1/.007\). Since \(\sum |c_j|\le250 e^{24}\) and \(|\partial_\theta(k|y-s_j|)|<6\), both \(f\) and \(\partial_\theta f\) are bounded by \(10^{27}\) on this second strip.

Use Fourier cutoffs at orders \(n=680\) in \(\theta\) and \(m=40\) in \(\phi\). For the first variable write \(\rho=.94\). The Fourier tail and its first derivative have respective upper bounds
\[
 T=2\cdot 10^8\frac{\rho^{n+1}}{1-\rho},\qquad
 T_1=2\cdot10^8\rho^{n+1}
       \left(\frac{n+1}{1-\rho}+\frac{\rho}{(1-\rho)^2}\right).
\]
The tail of either quantity in the second variable is bounded by \(S=2\cdot10^{27}e^{-2(m+1)}/(1-e^{-2})\). For an order-\(n\) trigonometric polynomial and \(M>3n\) equispaced nodes the sup norm is at most three times its maximum on the nodes. Convolving the discrete samples with \(2F_{2n}-F_n\), where \(F_n\) is the Fejér kernel of degree \(n-1\), reproduces the polynomial since the multiplier is one through \(n\) and no Fourier aliases can enter. Each nonnegative kernel has discrete average one. This proves the factor three. Bernstein's inequality bounds the derivative of the truncated polynomial by \(n\) times its sup norm. If the certified grid maximum is \(e\), applying these bounds consecutively yields
\[
 \|f\|_\infty\le F_0=3(3e+4T)+4S,\qquad
 \|f_\theta\|_\infty\le F_1=3[3n(e+T)+T_1]+4S.
\]
The verified numbers are \(F_0<4.280\cdot10^{-8}\) and \(F_1<1.384\cdot10^{-5}\).

The actual scattered-field error \(v=w_k-w^a\) has Dirichlet trace \(-f\) and is outgoing. Apply the two-dimensional star-shaped Morawetz identity, as derived in [winding-error.md](winding-error.md), with \(R_0=\max |y|=1\), \(\beta=\min y\cdot\nu=.1\), \(L\le2\pi\), \(|dy/d\theta|\ge.1\). In terms of arclength \(s\),
\[
 \|\partial_\nu v\|_2\le
 (2R_0/\beta+\sqrt{R_0/\beta})\,\|f_s\|_2+
         2(1/2+kR_0)\|f\|_2/\beta .
\]
For all observation points on the rectangle, \(k\,\mathrm{dist}(x,\partial D)\ge q\ge3\). The rational table checks \(|H_0^{(1)}|, |(H_0^{(1)})'|<1\) over the kernel argument range needed (it lies inside \([3,10)\)). Green's representation consequently gives
\[
 |v(x)|\le \tfrac14\sqrt L\,\|\partial_\nu v\|_2
                     +\tfrac{4.25}4 L F_0
            \le170F_0+370F_1<.005128 .
\]

**What worked.** Controlling the wall derivative analytically from two-variable oversampling makes the trace estimate valid for every frequency in the rectangle. **Limitation.** The positive existence margin on the narrower edge is about \(0.006\), requiring a small absolute field error.

## Experiment 3. Certify four signs

Apply the same real Hankel table to the explicit approximate \(R^a=-e^{i(kb+q)}w^a\) at edge nodes. Its derivative with respect to \(q\) is at most \(A/2\). The kernel argument is \(z_j=\sqrt{(ks_{jx})^2+(q+k(b-s_{jy}))^2}\), so \(|\partial_q z_j|\le1,\ |\partial_k z_j|<2\). Since \(|\partial_\phi k|\le1/2,\ |\partial_\phi(kb)|\le.05\), the \(\phi\) derivative is bounded by \((A_1+2A)/4\). Using \(16384\) steps across the \(q\) interval and \(32768\) steps across \(\phi\in[0,\pi]\), adding these derivative margins, \(10^{-8}\) for the target evaluation, and the PDE error produces the following outward rounded enclosures for the **exact** physical field.

| Edge | Quantity | Lower | Upper |
|---|---|---:|---:|
| \(k=13/4\) | \(\Re R\) | .95413 | .97451 |
| \(k=17/4\) | \(\Re R\) | 1.00608 | 1.02478 |
| \(q=25/8\) | \(\Im R\) | −.16735 | −.05322 |
| \(q=103/32\) | \(\Im R\) | .00939 | .13354 |

By continuous dependence of the exterior Dirichlet scattering solution on positive \(k\), \(R\) is continuous on this rectangle. The Poincaré–Miranda theorem applied to \((\Re R-1,\Im R)\) gives an interior point with \(R=1\), as asserted. Also \(|w|>1\) throughout the indicated interval of the front ray at the *fixed* \(k=17/4\).

**What worked.** The sign test proves an exact zero with deterministic bounds and allows both coordinates of its position to vary within stated intervals. **Limitation.** A different ray from the front side of this same ellipse or a curved path to infinity could still avoid the zero set.

## Experiment 4. Test vertical detours at the very same frequencies

On the vertical half-line from \((.96,.028)\), the [detour test](front_ray_detour.py) checked thirteen frequencies across the same interval and 179 positive heights through 50. The least sampled value of \((1-|w_k|)/\min(t,1)\) was about .344 and the least sampled \(|u_k|/\min(t,1)\) was about .348. The line from the wall point of abscissa .2 already exhibited \(|w|>1\); lines at .4, .6, .75, .85, .92, and .96 each had positive sampled margins. [Raw results](front-ray-detour.log)

**What worked.** Moving the starting point along the fixed wall gave explicit candidate escape paths despite the certified axial zero. **Limitation.** This shorter exploratory grid does not certify the whole height-frequency strip or arbitrarily short distances to the wall. Independently, the subsequent [angular-fiber theorem](soft-ellipse-angular-audit.md) now excludes every alternative enclosing obstacle throughout this example's frequency interval, including the frequency at the certified axial zero.

## Reproduction and numerical arithmetic

Run [front_ray_certificate.py](front_ray_certificate.py) with NumPy and ordinary round-to-nearest binary64. The recorded [verification output](front-ray-certificate.log) includes the grid bound, field bound, and four edge checks. The initializer uses [front_ray_search.py](front_ray_search.py) and the operating system's Bessel functions to select coefficients only. The independent checker uses [front_ray_kernels.py](front_ray_kernels.py) and the rational midpoint machinery in [winding_bessel.py](winding_bessel.py).

The real Hankel table covers \([2^{-7},10)\). Below one the bin width is \(2^e/32\) for a bin in \([2^e,2^{e+1})\). From one upwards it is \(1/32\). At dyadic centers \(c\) the exact-rational series and correctly rounded Decimal logarithm enclose \(J_0,Y_0\) and their first derivatives. The Bessel equation gives their degree-12 Taylor coefficients. If \(B_c\) bounds a real component and its derivative at \(c\), both are bounded by \(5B_c\) on the complex disk of radius \(R_c=\min(c/2,1/2)\), by Gronwall for the first-order ODE. Thus \(5B_c(h/R_c)^{13}/(1-h/R_c)\) bounds the truncation error at bin half-width \(h\). The checker sums this, coefficient conversion, and Horner roundoff as rationals; the total is below \(10^{-13}\) for each component. The real-axis ODE bound \(B_c\exp[(1+1/(c-h))h]\) also certifies the derivative bounds used above. Each real component and its derivative is less than 100 everywhere checked, 2.5 on \([.4,10)\), and .5 on \([3,10)\). The dyadic bin reduction uses exact binary shifts and Sterbenz subtraction. [Power series and arithmetic details](winding-error.md)

The dyadic angular grids use explicit quadrant reduction, Taylor expansions of sine and cosine on \([-\pi/4,\pi/4]\), and an absolute \(2\cdot10^{-15}\) bound per component. For example the angles have rounding error below \(2\cdot10^{-16}\) after the exact dyadic step. Taylor degree 22/23 has truncation smaller than \(10^{-24}\), and in the nested recurrence each decrement is less than .31, with all subsequent multipliers at most .052. This bounds the cumulative evaluation error below the quoted margin. For the wall, each trigonometric coordinate error is respectively below \(2\cdot10^{-15}\) and \(2.2\cdot10^{-16}\) including multiplication by \(b\). The resulting Euclidean norm error, two coordinate subtractions, positive square-sum and square root, final multiplication and wavenumber rounding give a kernel-argument error below \(2\cdot10^{-14}\). The phase evaluator has an absolute \(4\cdot10^{-15}\) margin for its own input. If \(u=2^{-53}\), the kernel dot product allows \(8Nu\sum |H_jw_j|\) before multiplication by \(1/4\). Weight evaluation allows an \(\ell^1\) error of \(2\cdot10^{-14}A\), covering \(2\cdot10^{-15}+8(12+1)u\) times \(A\). An additional \(2\cdot10^{-14}\) covers incident-phase errors and the final addition. Edge evaluation uses the same operations with argument bounded away from zero and \(A<70\), so the separate \(10^{-8}\) margin covers all rounding errors there.
