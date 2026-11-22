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
