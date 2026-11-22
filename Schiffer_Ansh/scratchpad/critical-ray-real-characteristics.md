# Inward reflection from the physical exterior ray at the first Laurent critical point

For the \(k=16\) asymmetric test oval set \(t_*=.6742554918109668+.07812339696010268i\), \(\theta_*=\arg t_*\), \(T=-\log|t_*|\simeq.3874784\), and \(X(s)=f(e^{s+i\theta_*})\). The rounded values quoted here are for the numerical test; the [critical-point checker](laurent_oval_pole_access.py) supplies validated enclosures. The true pullback has four distinct continuation sheets by the [simple finite branch point covering theorem](algebraic.md). A zero-free path from the true wall to this one critical point excludes every strictly nested soft rival. Indeed the native field of a putative rival would first continue as the given pullback along \(X(-s)\). Nonzero values keep this physical path in its fluid exterior. If the endpoint is also nonzero, the rival field is analytic there, so its pullback is invariant under the local degree-two interchange. Distinctness of the two physical sheet germs forbids this. A nonzero one-sided conormal at the start is sufficient for an initial fluid arc.

## 1. A hyperbolic boundary problem using only real exterior input

Let \(H(s,t)\) be the complexified pullback with characteristic coordinates \(z=X(s),\ \zeta=\overline{X(t)}\) for real \(s,t\) (for complex neighborhoods take the conjugation after reflecting the argument). In particular \(H(s,s)=U(X(s))\). On \([-T,T]^2\) use
\[
 H_{st}=-(k^2/4)X'(s)\overline{X'(t)}H,\qquad H(s,-s)=0 .
\]
No coefficient divides by \(X'\), including at \(s=-T\). A constructive continuation can use the equation itself, with the local analytic solution at \(s=t=0\). On the positive quadrant Cauchy data on its diagonal are the *real native* total \(U(X(s))\) and the angular derivative \(\partial_\theta U\), related by \(H_s-H_t=-i\partial_\theta U\). As a real hyperbolic Goursat equation in two independent characteristic logs this determines the positive quadrant by the usual Volterra iteration on the triangles on either side of its diagonal. It provides \(A(s)=H(s,0)\) and \(\tilde A(s)=H(0,s)\) for \(s\ge0\). The solution is bounded continuously in real exterior Cauchy data here; this does not require estimating the Fourier Cauchy continuation of an arbitrary perturbed true-wall pressure.

For the first mixed quadrant, \(G(s,v)=H(s,-v)\), \(Q(s,v)=(k^2/4)X'(s)\overline{X'(-v)}\). For all \(0\le s,v\le T\),
\[
 G(s,v)=A(s)-A(v)+\int_v^s\!\!da\int_0^v Q(a,b)G(a,b)\,db .
\]
The oriented upper integral applies also for \(s<v\). This identity uses \(G(v,v)=0\). It is Volterra in \(v\), gives the missing axis \(H(0,-v)\), and stays regular to the critical point. Switching the two characteristics gives \(H(-s,0)\) from \(\tilde A\), with conjugate coefficients. For example the nonconstant part of each native axis propagates in sup norm with a bound \(2\exp[(k^2/4)L_+L_-]\), where \(L_\pm=\int_0^T|X'(\pm s)|ds\). This follows at once by the integral Grönwall inequality with \(Q\) factored. The approximate geometric lengths are \(L_+=.74847,\ L_-=.26371\).

In the negative quadrant solve the ordinary two-axis Goursat equation for \(N(s,v)=H(-s,-v)\). Picard iteration gives a sup error amplification at most \(I_0(kL_-)\) times the sum of the two input axis errors. All the constructed Goursat solutions agree with the original native analytic continuation on their local overlapping germs, by the equations and uniqueness. This gives \(U(X(-s))=N(s,s)\) without evaluating complex conormal data.

## 2. An independent numerical test

The [reflection experiment](laurent_real_characteristic_path.py) fits the physical scattered field by exterior-valid interior monopoles and evaluates only the real native exterior pressure and its real angular derivative. For each characteristic rectangle the integral of the mixed derivative uses a four-corner average times its exact factored coefficient integral. The two first off-diagonals on the native square follow from a Taylor expansion using the PDE and the physical midpoint derivative. The mixed quadrants are filled from the zero diagonal in both directions along one coordinate, then the negative quadrant from its two axes. These are finite-difference approximations.

With 256 native sources the minima of the sampled \(|U(X(-s))/s|\) at 256, 512 and 1024 intervals were approximately .01541141, .01541064 and .01541045. The minimum approached the wall. At 1024 intervals, \(U(X(-T))/(-T)\) was \(-6.6161083894+1.5811527438i\). Increasing the native fit from 256 to 320 sources changed this endpoint by less than \(2\,10^{-10}\). These computations support this short ray; they are not interval enclosures of its nonvanishing.

## 3. Enclosing pointwise native pressure and the near-wall real gradients

Write \(e=\widetilde U-U,\ f_0=e|_\Gamma,\ p=\partial_\nu e,\ \tilde q=\partial_\nu\widetilde U\), and use the actual fundamental solution \(iH_0^{(1)}/4\). The exact native adjoint equation, even at an interior Dirichlet eigenvalue, is
\[
 (1/2+K')q=\partial_\nu I.
\]
The physical single layer for \(I-U\) and its exterior jump yield this identity. Define \(r(x)=\partial_\nu I(x)-\tilde q(x)/2-(K'\tilde q)(x)\). At every real wall point,
\[
 |p(x)|\le 2|r(x)|+
 2\|K'(x,\cdot)/\sqrt{h}\|_{L^2(\Gamma)}\|\sqrt h\,p\|_{L^2(\Gamma)} .
\]
The wall-integral kernel \(K'\) is bounded on a smooth planar wall: its apparent inverse-square singularity is multiplied by \((x-y)\cdot\nu(x)=O(|x-y|^2)\). The integral for \(r\) is an ordinary finite integral even at the evaluation point. Its near-diagonal expansion contains the bounded geometric limiting value and an \(O(|x-y|^2\log|x-y|)\) remainder for an analytic wall. Uniform norms can use finite parameter boxes and this expanded kernel. The [exterior multiplier](mfs-beam-residual-validation.md) gives the other factor from \(f_0,\partial_\tau f_0\); their finite-grid RMS controls follow from the strip argument for the residual, applying Cauchy's estimate on a slightly smaller strip to its derivative. This is an explicit way to turn a trial and its measurable residuals into a physical pointwise conormal estimate, without inverting the adjoint equation. A value-only bound on \(f_0\) alone does not control \(p(x)\).

For a real exterior collar let \(\Gamma\Subset B_R(0)\) and \(\Omega=B_R\setminus D\). Applying the real-exterior multiplier of Experiment 3 of the [core test](beam-finite-grid-and-hidden-geometries.md) with phase \(\max(|x|,R)\) to \(e\) gives
\[
 \|e\|_{H_k^1(\Omega)}^2\le
 \int_\Gamma h(|\partial_\tau f_0|^2-k^2|f_0|^2)+
 \int_\Gamma |(x-h\nu)\cdot\nabla_\Gamma f_0+(1/2-ikR)f_0|^2/h .
\]
To see the inequality, integrate the multiplier on the full exterior. Its outer flux tends to zero; the bulk on \(B_R\) is the positive Helmholtz energy, and the exterior bulk is nonnegative. Completing the square in the inner boundary derivative leaves exactly the right side. For either Cartesian gradient \(v=\partial_j e\) its real wall trace is bounded by \(\sup|p|+\sup|\partial_\tau f_0|\). On the outer circle the usual Green formula bounds \(v\) from \(f_0,p\) with ordinary smooth kernels at a positive distance from the wall. The equation \(-\Delta v=k^2v\), harmonic lifting, and positivity of the Dirichlet Laplace Green function in \(\Omega\) give
\[
 \sup_\Omega |v|\le\sup_{\partial\Omega}|v|+
       k^2R\,\|v\|_{L^2(\Omega)}/\sqrt{2\pi}.
\]
Indeed \(G_\Omega(x,y)\le G_{B_R}(x,y)\le(2\pi)^{-1}\log(2R/|x-y|)\), whose squared integral in \(y\) is at most \(R^2/(2\pi)\). This supplies quantitative real input bounds even at the wall; for \(e(X(s))-e(X(0))\) the gradient bound gains a factor of the short physical ray length. The hyperbolic propagation constants should likewise be evaluated at each prefix \(s\) when enclosing a quotient by \(s\).

**What worked.** The two characteristic logs convert the apparent inward elliptic continuation into nonlocal reflection from a short real exterior curve. Two distinct numerical native fits yield the same sampled nonzero path and agree on its critical endpoint. The adjoint equation yields a pointwise pressure certificate from an ordinary integral residual and the previously established \(L^2\) pressure bound. **What remains.** A validated discretization of the hyperbolic transfer and adequate numerical bounds on its continuous real input, including the adjoint residual or an equivalent alternative, are still required to certify the entire ray for the prescribed oval.

## 4. A real pointwise pressure bound without singular panel quadrature

Take \(F_j=\sup_\theta |\partial_\theta^j f_0|\), \(m=1.225,\ M=2.775,\ M_2=3.365\). The speed lies between \(m\) and \(M\), and \(|z''|\le M_2\). For angular separation \(u\in[-\pi,\pi]\), the Laurent sum gives \(|z(\theta+u)-z(\theta)|\ge 2m|\sin(u/2)|\ge 2m|u|/\pi\), by telescoping each negative Laurent monomial against the leading \(2t\). For \(0<x\le81\), \(|xH_1^{(1)}(x)|<8.3\) and \(|H_0^{(1)}(x)|\le\sqrt{2/(\pi x)}\). For example, rotate the real \(H_0\) Laplace integral after the outgoing phase is removed to obtain
\[
 H_0^{(1)}(x)=C e^{ix}\int_0^\infty e^{-xs}s^{-1/2}(2+is)^{-1/2}ds,\qquad |C|=2/\pi .
\]
Differentiating inserts \(i-s\). Bounding \(|i-s|\le1+s\) gives \(|H_1^{(1)}(x)|\le\sqrt{2/(\pi x)}(1+1/(2x))\), sufficient for \(x\ge1\). For \(x<1\), bound the differentiated nonexponential integrand by \(s^{-1/2}\) for \(s\le1\) and \(\sqrt2\) for \(s\ge1\). This gives \(x|H_1| \le 2(2+\sqrt2)/\pi\). The same undifferentiated integral yields the displayed \(H_0\) bound.

The exterior Calderón relations for the outgoing error give \((1/2+K')p=W f_0\), up to the sign convention for the hypersingular operator \(W\). Maue's formula for \(Wf_0\) consists, up to signs, of
\[
 \partial_{\tau_x}\int_\Gamma \Phi(x,y) \partial_\tau f_0(y)\,ds_y,\qquad
 k^2\int_\Gamma \Phi(x,y)\nu_x\cdot\nu_y\, f_0(y)\,ds_y .
\]
In the first integral \(\partial_\tau f_0\,ds_y=f_0'(\theta_y)d\theta_y\). Subtract \(f'_0(\theta_x)\) in its differentiated integrand, leaving an absolute bound from \(|u|F_2|\nabla\Phi|\). In the remaining constant-density term add \(\partial_{\theta_y}\Phi/|z'(\theta_x)|\), whose full angular principal value is zero by periodicity and the same leading logarithm on both sides. This leaves \((\tau_x-z'(\theta_y)/|z'(\theta_x)|)\cdot\nabla_x\Phi\), bounded by \(M_2|u||\nabla\Phi|/m\). Since \(|u||\nabla\Phi|\le(8.3/4)\pi/(2m)\), the first entire integral is bounded by \(17(F_2+2.75F_1)\). The second is bounded by \(k^2 M F_0\int_{-\pi}^{\pi}\sqrt{2/(\pi k\,2m|u|/\pi)}\,du/4 < 290 F_0\). Thus
\[
 \|W f_0\|_\infty < 18(F_2+2.8F_1)+290F_0 .
\]
The adjoint normal derivative kernel uses in addition \(|(x-y)\cdot\nu_x|\le M_2|u|^2/2\). The same estimates give \(|K'|<5.75\), hence \(\sup_x\|K'(x,\cdot)/\sqrt h\|_2<20.5\) since \(h>1.5\). A completely real uniform pressure-error bound is
\[
 \|p\|_\infty\le 36(F_2+2.8 F_1)+580F_0+41P,\qquad
 P=B+\sqrt{B^2+C},
\]
where \(B=\sqrt{2\pi M/1.5}\,[2.53 F_1/m+(1/2+16\cdot2.53)F_0]\), \(C=2\pi M\,2.53(F_1/m)^2\). Here \(P\) bounds the weighted \(L^2\) normal derivative by the exterior conormal multiplier. For a verified scalar RMS residual \(\epsilon\), a strip bound \(M_0\) of width \(a\) gives
\[
 F_j\le \epsilon\Big(\sum_{|n|\le H}|n|^{2j}\Big)^{1/2}
         +2M_0\sum_{n>H}n^j e^{-an},\quad j=0,1,2,
\]
with \(|0|^0=1\). This last inequality combines Parseval and the individual tail bound by contour shift. Sources and coefficients of the shared 448-source trial are recorded as exact dyadic numbers in [the main experiment](soft-cubic-mfs448-trial.json).

## 5. Certified short return for the specified oval

For the prescribed \(k=16\) and plane \(I=e^{16ix}\), the actual physical pullback satisfies
\[
     |U(X(-s))|>.005\,s/T\qquad (0<s\le T).
\]
Thus this unmodified nonsymmetric analytic obstacle has no strictly contained admissible sound-soft equal-data rival. The argument allows multiple rival components. The following proof replaces the finite-difference evidence and the unquantified transfer errors in §§2–3.

It uses the [frozen trial](soft-cubic-mfs448-trial.json), its [independent real residual verification](soft-cubic-mfs448-residual.py), five [explicit polynomials](cubic_ray_cheb48.json) and the [three-part Arb checker](critical_ray_scalar_certificate.py). The [trial polynomial generator](critical_ray_scalar_reflection.py) is numerical and is dispensable for verification. The true native exterior and the frozen trial differ by \(e\) satisfying \(|e|_\Gamma<1.781\,10^{-13}\) and \(|\nabla e|<5.268\,10^{-7}\) on \(B_4\setminus D\). The first bound is on the true wall. The second follows from §§3–4 and the residual derivative bounds \(F_1<2.288\,10^{-11}, F_2<7.141\,10^{-9}\). The entire required positive ray segment is in \(B_4\). The 448 frozen source positions, as well as the strengths, are exact dyadic numbers.

Use the scaled real argument \(v=s/T\in[0,1]\) and write
\[
  x(v)=X(Tv)-X(0),\qquad h(v)=X(0)-X(-Tv),\qquad y(v)=\overline{h(v)} .
\]
For analytic continuation in \(v\), conjugated functions are extended by conjugating the reflected argument. All the equations below are exact for real parameters. The first positive axis is \(A(v)=\mathcal U(X(Tv),\overline{X(0)})\); the opposite axis uses the other characteristic. The mixed square has two axes \(A,B\) and \(G_{uv}=64 x'(u)y'(v)G\). For zero common value \(A(0)=B(0)=0\), its exact solution is
\[
 \begin{split}
 G(s,v)&=A(s)+B(v)
       -\int_0^s A(u)\,\partial_u R(s,u;v,0)\,du
       -\int_0^v B(w)\,\partial_w R(s,0;v,w)\,dw,\\
 R(s,u;v,w)&=\phi_0\big(64[x(s)-x(u)][y(v)-y(w)]\big),\qquad
 \phi_0(z)=\sum_{j\ge0} z^j/(j!)^2 .
 \end{split}
\]
Termwise differentiation verifies the Goursat equation and both axis values. Equivalently integrate \(A'\) and \(B'\) against the kernel and integrate by parts. The genuine mixed solution is characterized by \(G(v,v)=0\). Swapping the characteristics conjugates the coordinate factors, with no conjugation of the prescribed field data. On the last, negative square the same formula uses \(h,\bar h,-64\) and the two inferred axes in their proper order. Its diagonal is the required field.

The first two archived polynomials approximate \(A\) and the opposite positive axis. The next two approximate the two unknown mixed axes. The last polynomial approximates the final inward diagonal. Each has degree at most 48 in \(v\), with its value at \(v=0\) subtracted exactly in the verifier. Three checks complete the argument.

1. For the two native trial axes, evaluate the derivative of the actual frozen sum on 401 Chebyshev–Lobatto abscissae in \(v\). In the first axis the squared Hankel argument is \(w^2=256(X(Tv)-p)(\overline{X(0)}-\bar p)\). The other axis conjugates the geometric variables alone. This is the native branch since the two source differences have positive real part. On the Bernstein ellipse of parameter \(1.15\) in \(2v-1\), \(v\) is within .075 of \([0,1]\), the physical coordinate moves by less than .126 from its corresponding real point, and each source has real part below 2.224. Both argument factors have positive real part, the real point on the native ray has real part greater than 2.46, and \(|X(Tv)-p|<6\) follows from the wall point, .886 of total additional displacement, and the source bound. Consequently \(\Re w>.02\) and \(|\Im w|<7.1\). The latter follows from \(|\Im\sqrt{(a-p)(\bar b-\bar p)}|\le |a-b|/2\), which is the triangle inequality after expanding the squared lengths. The real Hankel integral of §4 gives \(|H_1(w)|\le e^{|\Im w|}\sqrt{2/(\pi\Re w)}(1+1/(2\Re w))\). The total derivative comparison is bounded by \(10^{11}\) on this ellipse. With \(\Lambda_n\le 1+(2/\pi)\log(n+1)\) for the Chebyshev–Lobatto interpolation norm, the real supremum of an analytic residual is at most \(\Lambda_n\max_{\rm nodes}|r|+4 M\rho^{-n}/(\rho-1)\). The uniform derivative errors for both trial axes are less than \(6.356\,10^{-10}\) in \(v\).
2. Use the exact Goursat formula with the polynomial mixed axes and polynomial positive axes. Both resulting mixed diagonals should vanish, and the two polynomial mixed axes as input to the last square should reproduce the final polynomial. Verify these three residuals simultaneously. Substitute \(u=vt\) or \(w=vt\) to integrate over a fixed unit interval. The derivative of the kernel with respect to its argument is \(\phi_1(z)=\sum z^j/(j!(j+1)!)\). The check uses 96-point Gauss–Legendre quadrature in \(t\), followed by degree-176 Chebyshev interpolation in \(v\). When either variable is real and the other is in the Bernstein ellipse of parameter 2, \(|v|,|u|,|v-u|\le1.125\). The coordinate derivatives have modulus at most \(5T\) there. Hence the absolute kernel arguments are below 310, \(|\phi_1|\le e^{2\sqrt{310}}\), and each complete integrand and each integrated residual is bounded by \(M=10^{26}\). These bounds apply separately in the two variables, which suffices for both estimates. Gaussian exactness on degree 191 gives error at most \(4M 2^{-191}\), by comparison with the truncated Chebyshev series and positivity of all weights. For a residual with an upper bound \(\delta\) on its 177 abscissae, the uniform derivative bound is \(2n^2\Lambda_n\delta +16M(n+1)^2 2^{-n}\), with \(n=176\). This follows by Markov on the interpolant and summing the derivative tails, including the aliased Chebyshev terms. The certified residuals all satisfy \(\|r\|_\infty<2.68\,10^{-13}\), \(\|r'\|_\infty<1.66\,10^{-8}\). Their values at zero vanish exactly.
3. Transfer the real true-to-trial gradient error, the positive-axis polynomial derivative error, and the three diagonal residuals through positive scalar inequalities on 256 intervals. On a native triangle \([b,a]\), the free Cauchy solution has size at most \(F_0+G\ell(a)\), where \(G=\|\nabla e\|_\infty\) and \(\ell(a)\) is positive-ray arclength to \(a\). Indeed its formula is the average of the two diagonal values plus or minus half the integral of the angular Cauchy datum. The two native axes obey the same estimate. The Duhamel kernel is bounded by \(64|x'(u)||x'(w)|\) integrated over \(b\le w\le u\le a\). Each iterate orders two additional real arclength variables, so the full error on that triangle is bounded by \((F_0+G\ell(a))\cosh(8[\ell(a)-\ell(b)])\). Differentiating the formula at the upper axis endpoint gives a bound on the variation of the native error. Specifically, if \(p_i,m_i\) bound positive and negative arclengths on cell \(i\), \(L_i=\sum_{j<i}p_j\), the positive-axis error varies on that cell by at most
\[
 p_i\big[G+64(F_0+GL_{i+1})\sum_{j\le i} p_j\cosh(8[L_{i+1}-L_j])\big]
       +10^{-7}/256.
\]
The last term pays the certified axis polynomial error. In the mixed triangle, subtract the two solutions, with polynomial-diagonal error \(r\), to obtain the exact identity
\[
 D(s,v)=-r(v)+D(s,0)-D(v,0)+
 64\int_v^s x'(a)\,da\int_0^v y'(b)D(a,b)\,db .
\]
For \(s\) in cell \(i\), \(v\) in cell \(j\), sum the positive-axis variations between these cells inclusive. In the double integral take absolute values and sum over \(a\)-cells between \(i,j\) inclusive, \(b\)-cells up to \(j\) inclusive. All rows \(b<j\) have already been bounded. In the same row, start with \(i=j\), then move outward in either direction, dividing by \(1-64p_i m_j>0\) for the one remaining cell. This bounds the unknown axis at \(s=0\). The last square uses the same positive rectangle sum with side lengths \(m_i,m_j\), sweeping both coordinates upward from its inferred axes and adding the last diagonal residual. On \([0,v]\) inside the very first cell, divide before taking the limit: the axis-variation bound and each diagonal residual are proportional to \(v\), using their derivative bounds; both denominators are bounded below by the same full first-cell denominators. The result includes every \(v\downarrow0\).

The checker obtained first-cell error at most \(7.889\,10^{-7}v\), and endpoint error below .000906. To compare with the physical magnitude, it divides the final trial polynomial by \(v\) exactly, uses the Chebyshev derivative bound on the quotient (less than 26.716), and adaptively subdivides real cells until the claimed magnitude margin holds on each closed subinterval. It certified \(|U|/v>.005\) on 3,654 intervals.

The enclosing-rival consequence can be seen directly without sheets of the field away from the selected path. For strictly contained \(K\) with equal data, the component of \(f^{-1}(E_K)\) containing the simple pole at infinity maps conformally onto \(E_K\), by the [two-pole separation proof](beam-finite-grid-and-hidden-geometries.md). The initial \(f(e^{i\theta_*})\) lies in the rival exterior, and its positive parameter ray connects to infinity. Along the negative ray the candidate physical pullback equals the calculated analytic germ until first physical contact with \(K\). The certified nonzero field forbids such a contact, including at the endpoint. But then \(t_*\) would belong to the conformal component, contradicting \(f'(t_*)=0\).

**Outcome.** The scalar Riemann integrals and real exterior norm bounds prove the claimed exclusion for the actual cubic at one specified plane wave. The numerical finite-difference method found the correct path but could not certify continuous nonvanishing on its own. The interior argument uses strict containment; intersections, components outside the true obstacle and same-sided boundary contact require the independent exterior and contact results.

## 6. A certified physical obstruction at the terminal fold

The true slope in the scaled inward variable satisfies the additional estimate
\[
 \left|\left.\frac{d}{dv}U(X(-Tv))\right|_{v=1}-
       (28.37851465392+.04184749868\,i)\right|<.007164 .
\]
In particular its real part exceeds 28. This gives a local proof of the final contradiction in §5, using neither the degree of the global Laurent map nor the continuation of the inverse over the entire rival exterior.

Indeed \(h'(1)=y'(1)=0\) exactly, by the quartic defining the critical point. For either mixed square, differentiate the error identity of §5 at \(s=0,v=1\):
\[
 D_B'(1)=-r'(1)-D_A'(1)
       -64x'(1)\int_0^1 y'(b)D(1,b)\,db.
\]
The additional upper-endpoint term contains \(y'(1)\) and vanishes. The last-cell bound on \(|D_A'|\) is 256 times its axis-variation budget: the derivation bounds the supremum of the derivative by exactly this expression as the \(p_i\) are interval length times a speed supremum. The preceding row sweep has already bounded every \(D(1,b)\). For the negative square, differentiating its double-integral Goursat identity on the terminal diagonal leaves just the sum of its two axis derivatives; both remaining terms contain \(h'(1)\) or its conjugate. This bounds the derivative discrepancy between the true inward diagonal and the degree-48 polynomial by twice the mixed-axis derivative error plus the final diagonal residual derivative. The third Arb check gives the displayed result.

The nonzero inward path prevents a first physical contact with any strictly contained candidate. At the endpoint the rival field would therefore be analytic in physical space and its composition with \(v\mapsto X(-Tv)\) would have derivative zero by the chain rule. This contradicts the lower bound above.

Both tests are stable under perturbations of \(k,d\) and the analytic wall parametrization. For example choose a fixed complex neighborhood of the selected compact spoke \(t=e^{s+i\theta_*}\), \(-T\le s\le T\), including a disk about \(t_*\); assume the boundary embedding remains close in \(C^2\) and its defining holomorphic parameter function remains close on this neighborhood with a slightly smaller working neighborhood. The simple critical point persists by Rouché, and its argument and depth change continuously. The native positive segment stays in the physical exterior, by positive wall transversality initially and positive clearance on its compact remainder. Native pressure and gradient Cauchy data converge uniformly there under smooth graph perturbations by the fixed exterior resolvent and boundary regularity (one may use \(C^{2,\alpha}\) graph proximity to fix Hölder estimates). The hyperbolic integral solutions and their first derivatives vary continuously on the resulting compact normalized squares. This follows from the triangle estimates at the positive axes, the differentiated mixed Volterra identity and its uniformly bounded integral iterates, then the smooth final two-axis formula. No coefficient divides by the projected speed at the fold. All native walls have zero value at \(v=0\), so \(C^1\) convergence also gives uniform convergence of their inward values divided by \(v\). The positive lower bounds in §§5–6 then persist.

This last argument only uses a local analytic arc of the true boundary whose parametrization reaches the required complex spoke; small \(C^{2,\alpha}\) changes elsewhere can leave the arc fixed. Arbitrary smooth changes of the marked arc itself need additional control of its complex continuation. The conditions concern the prescribed true wall and impose no topology, smooth-chart or frequency prior on strictly nested rivals beyond the stated admissibility assumptions.
