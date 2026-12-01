# Exact two-mode returns can approach a traveling plane at both native walls

Fix a positive wavenumber and a unit incident direction in the plane. There are strictly nested round sound-soft disks, each pair with a shell eigenspace of **exactly two real dimensions**, and smooth Herglotz illuminations with the following properties.

* Each illumination gives exactly the same nonzero scattered field for its two disks. Its native real quadratures span the full shell eigenspace.
* The incident angular distributions tend to the single prescribed unit point mass against every smooth test. The entire incident pressures tend to the unit traveling plane, with all fixed orders of derivatives, on **two growing balls**, one centered on each actual wall. The inner wall passes through the same point in every experiment.
* Along the normal segment between those centers the incident pressure is exactly zero somewhere. Each disk pair is distinguished by the literal prescribed plane.

Thus even testing the incoming moments to arbitrarily fine fixed precision and comparing the illumination on growing physical patches at both walls can accept a two-mode return. The radii and shell thickness grow, and the angular total variations diverge. Prior examples prescribe finitely many incident moments exactly for a simple shell mode, or give full differential rank inside a three-dimensional return space. [Exact finite moments](14-exact-finite-moments.md) · [Differential rank](16-infinite-rank.md)

## The annulus and its full mode space

Scale to \(k=1\), orient the target plane as \(p(x)=e^{ix_2}\), and take integers \(m\to\infty\). Set \(r_0=m+m^{2/3}\) and
\[
 Q(r)=1-(m^2-1/4)/r^2,\qquad h=\sqrt{Q(r_0)}\asymp m^{-1/6}.
\]
The regular radial solution \(f(r)=\sqrt r J_m(r)\) solves \(f''+Qf=0\). In the coordinate \(t=h(r-r_0)\), its equation has coefficient \(Q(r_0+t/h)/h^2=1+O(m^{-1}h^{-3})=1+o(1)\) on every bounded \(t\)-interval. This follows from \(Q'=O(1/m)\) there. Every nonzero solution has a derivative zero at some \(r_*\in[r_0,r_0+4\pi/h]\) for large \(m\). Indeed, after normalizing its two scaled initial data to unit length, the solution and its scaled derivative are uniformly close to those of a unit sinusoid, by the integral equation.

Choose \(a\) within one unit of \(r_*\), and let \(b=b_m(a)\) be the **second** zero strictly after \(a\) of the order-\(m\) radial Dirichlet solution launched at \(a\). The choice of \(a\) can avoid every additional angular resonance, as proved below. On fixed bounded intervals of \(t=h(r-a)\) we have
\[
 \frac{f(a+t/h)}{f(a)}\longrightarrow\cos t,\qquad h(b-a)\longrightarrow2\pi .
 \tag{1}
\]
At \(r_*\), \(f'\) vanishes and \(f\ne0\). Moving the initial point by at most one gives \(f'(a)/(hf(a))=O(h)\) by the same scaled equation. The normalized Dirichlet solution with unit scaled initial derivative converges in \(C^1\) to \(\sin t\). Its first two positive zeros converge to \(\pi,2\pi\), by the simple limiting roots and derivative control near zero.

For fixed \(m\), \(b_m(a)\) is real analytic on \(a>0\) by the simple zero and analytic ODE. For each nonnegative integer \(l\ne m\), the corresponding two-endpoint determinant at \(a,b_m(a)\) is analytic and is not identically zero. Indeed as \(a\to\infty\) with \(m,l\) **fixed**, \(b_m(a)-a\to2\pi\) by translation of the radial ODE. The Dirichlet interval operators \(-\partial_r^2+(l^2-1/4)/r^2\) then have only their second eigenvalue near one, by min–max comparison with the free interval. That eigenvalue is strictly ordered between the two angular orders since the potentials are strictly ordered throughout the interval. It therefore differs from the exact order-\(m\) eigenvalue one. Avoid the countable union of discrete exceptional sets when choosing \(a\). Separation of variables now gives exactly the sine and cosine angular modes of order \(m\) in the shell.

## One incident and one scattered wave

Use polar coordinates \((r,\theta)\) about \((-a,0)\), with zero angle on the positive horizontal ray. With normalized angular measure \(d\phi/(2\pi)\), take
\[
 P_m(x)=\frac{J_m(r)}{J_m(a)}e^{im\theta},\qquad
 g_m(\phi)=\frac{i^{-m}e^{im\phi+ia\cos\phi}}{J_m(a)}.
 \tag{2}
\]
The circular plane-wave expansion gives \(P_m=H g_m\). Its outgoing scattered wave for the inner disk is \(-e^{im\theta}H_m^{(1)}(r)/H_m^{(1)}(a)\), which is nonzero. The total radial factor is a nonzero constant times the real Dirichlet solution launched at \(a\), by the Bessel Wronskian. It vanishes at \(b\), giving equality for the larger disk by exterior uniqueness. The factor \(e^{im\theta}\) gives two independent real quadratures even locally. Conversely an actual plane has nonzero coefficients in every angular order about this center. Equality would force its shell total into just order \(m\), contradicting, for example, its order-zero exterior radial solution, whose incoming coefficient is nonzero. [Circular wave expansion](https://dlmf.nist.gov/10.12) · [Wronskian](https://dlmf.nist.gov/10.5)

Let \(L=m^{1/12}\). On either ball of radius \(2L\) centered at \((0,0)\) or \((b-a,0)\), respectively, the argument \(h(r-a)\) tends uniformly to zero or \(2\pi\), by (1). Thus \(J_m(r)/J_m(a)\to1\) uniformly on their union, including the square-root radial normalization. Write a point as \((s+u,v)\) with \(s=0\) or \(b-a\). Then
\[
 m\theta=\frac m{a+s}v+O(mL^2/(a+s)^2)=v+o(1)
\]
uniformly there, since \(m/(a+s)=1+O(m^{-1/3})\). This proves uniform convergence to \(p\), and interior Helmholtz estimates on unit balls give all fixed spatial derivatives on the balls of radius \(L\). In particular \(e^{-ix_2}P_m\to1\) uniformly there. Between the balls, (1) gives opposite signs for the regular radial factor at scaled depths near zero and \(\pi\). Its intermediate zero lies on the central normal where \(p=1\). Rescaling by \(1/k\) and rotating gives the stated result at any prescribed plane.

## Convergence of the actual incident distributions

The normalization is polynomially bounded. For \(r\ge a\), \(E=f'^2+Qf^2\) satisfies \(0\le E'=Q'f^2\le (Q'/Q)E\). The fixed-order Bessel asymptotics at infinity give \(E(\infty)=2/\pi\) at **each** \(m\). Hence \((2/\pi)Q(a)\le E(a)\le2/\pi\). The preceding antinode choice gives \(|f'(a)|\le C h^2|f(a)|\) and \(Q(a)\asymp h^2\). It follows that
\[
        c m^{1/3}\le |J_m(a)|^{-1}\le C m^{1/2}.
\]
This reciprocal is exactly the total variation of \(g_m\,d\phi/(2\pi)\). [Fixed-order asymptotics](https://dlmf.nist.gov/10.17)

All trigonometric polynomial moments converge to evaluation at \(\phi_0=\pi/2\), by the derivatives of (2) at the origin and the proved local convergence. For a smooth test subtract a trigonometric polynomial matching its Taylor coefficients through order six at \(\phi_0\). Such interpolation follows from the powers of \(e^{i(\phi-\phi_0)}-1\). Cut the remaining integral off smoothly within angular distance \(2m^{-1/12}\) of \(\phi_0\). That part is \(O(m^{1/2}m^{-8/12})\) by the order-seven zero. On the rest the exponential phase \(S=m\phi+a\cos\phi\) satisfies \(S'\ge c m^{5/6}\) and \(|S''|\le Cm\), using \(a=m+O(m^{2/3})\). Integration by parts once, allowing \(O(m^{1/12})\) for the cutoff derivative, bounds the normalized remainder by
\[
 C m^{1/2}\big(m^{1/12-5/6}+m^{1-10/6}\big)=o(1).
\]
This proves distributional convergence to \(\delta_d\). Center and phase origins in every moment agree with those of the same prescribed plane on the two wall patches.

The construction leaves an exact single-plane collision open. It identifies where its approximants lose uniformity: a growing grazing shell, unbounded angular variation, and a complete radial cancellation between the two locally plane-like patches. Continuation or moments that probe that intervening region can distinguish these incident fields from the prescribed one.
