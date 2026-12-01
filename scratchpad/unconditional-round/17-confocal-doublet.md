# Two genuine wall-compatible modes pass the local derivative test at every order

At every prescribed \(k>0\) there are two strictly nested confocal planar ellipses whose common native field space has dimension **exactly two**. The two real modes extend to the entire exterior of the inner ellipse, vanish on both walls, and have precisely the same maximal joint derivative ranks on every interior ball as the two quadratures of a physical traveling-plane solution. This holds simultaneously at **all** derivative orders for the same two obstacles. Every single traveling plane distinguishes them.

This answers the question left by the [chamber derivative test](15-chamber-derivatives.md). Both whole-wall conditions can hold without yielding any additional linear constant-coefficient differential equation on the two modes. Their behavior far from the obstacles still distinguishes them from a traveling-plane total.

## Arrange exactly two modes

Fix \(q>0\), put \(c=2\sqrt q/k\), and use the elliptic coordinates
\[
 x_1=c\cosh\mu\cos\eta,\qquad x_2=c\sinh\mu\sin\eta .
\]
The walls will be \(\mu=s\) and \(\mu=t\) with \(0<s<t\). Separation gives the periodic angular operator \(A=-\partial_\eta^2+2q\cos 2\eta\) and the Dirichlet radial operator \(B_{s,t}=-\partial_\mu^2-2q\cosh 2\mu\). A product is a Helmholtz solution exactly when the two separated eigenvalues sum to zero. The periodic angular spectrum for \(q>0\) is simple, unbounded above, with lowest eigenvalue \(\alpha=a_0(q)\). Its ground state \(Y_\alpha\) can be chosen positive and even. [Elliptic separation](https://dlmf.nist.gov/28.32.i) · [Ordering of the Mathieu eigenvalues](https://dlmf.nist.gov/28.2.E25)

For \(s\ge1\) solve \(R''+(2q\cosh 2\mu-\alpha)R=0\), \(R(s)=0,\ R'(s)=1\). Let \(t(s)\) be its **second zero strictly after** \(s\). Oscillation follows from Sturm comparison on a tail. The zeros are simple and depend continuously on the initial point, so \(E_2(B_{s,t(s)})=-\alpha\) throughout. Choose an angular eigenvalue \(\beta>2q\cosh(2t(1))\). At \(s=1\) the first radial eigenvalue exceeds \(-\beta\), by the potential lower bound. As \(s\to\infty\) it tends to \(-\infty\). Indeed, if \(M=2q\cosh(2s)\) and \(\ell=t(s)-s\), Sturm comparison bounds \(\ell\) above by \(2\pi/\sqrt{M-\alpha}\) and below by \(2\pi/\sqrt{2q\cosh(2s+2\ell)-\alpha}\). Thus \(\ell\sqrt M\to2\pi\). A sine trial gives \(E_1\le\pi^2/\ell^2-M\). Eigenvalue continuity yields a finite \(s\) with \(E_1=-\beta\).

At this \(s,t\) only the first two radial levels can contribute, since \(E_j>-\alpha\) for \(j>2\) and every angular eigenvalue is at least \(\alpha\). Each contributing product is simple. Expansion in the complete periodic eigenbasis of \(A\) on each \(\mu\)-slice proves that these two products span the shell eigenspace. Both extend as real fields \(u_\gamma=R_\gamma(\mu)Y_\gamma(\eta)\), \(\gamma=\alpha,\beta\), for every \(\mu\ge s\). Restriction embeds the common native space in the shell eigenspace and contains both products, proving exact dimension two for any enclosing spheres.

A numerical instance with \(q=1\), \(\alpha=a_0(1)\), and \(\beta=a_4(1)\) gives \(s=0.4005830185\) and \(t=2.0265817182\). The computation shoots to the second zero of the first mode and the first zero of the second mode. Tightening the integration tolerance from \(10^{-9}\) to \(10^{-11}\) changes the reported endpoints by at most \(3.6\times10^{-11}\). The existence argument above works independently of this example. [Reproduce the shooting calculation](17-confocal-check.py)

## No extra differential equation at any order

The quotient \(Y_\beta/Y_\alpha\) cannot agree on an open angular interval with a rational function of \(z=e^{i\eta}\). Otherwise meromorphic continuation and the two angular equations, writing the quotient as \(H\), would give
\[
 \frac{Y_\alpha'}{Y_\alpha}
 =-\frac{H''+(\beta-\alpha)H}{2H'} .
\]
The quotient is nonconstant since \(\alpha\ne\beta\). The right side is rational in \(z\), since differentiation in \(\eta\) acts as \(iz\,\partial_z\). But \(g(\tau)=Y_\alpha(i\tau)\) is real, nontrivial and solves \(g''+(2q\cosh 2\tau-\alpha)g=0\). On a tail the coefficient is greater than one, so \(g\) has infinitely many simple zeros. These give poles of the logarithmic derivative at infinitely many distinct \(z=e^{-\tau}\), which is impossible for a rational function.

For clarity the outgoing part of each continued mode is nonzero. In the variable \(\rho=\sqrt q\,e^\mu\), \(Z=\sqrt\rho\,R_\gamma\) satisfies
\[
 Z''+\big[1+(1/4-\gamma)/\rho^2+q^2/\rho^4\big]Z=0 .
\]
Variation of constants against \(\cos\rho,\sin\rho\) gives limiting coefficients with an \(O(\rho^{-1})\) error. Indeed the coefficient system has an integrable matrix perturbation of size \(O(\rho^{-2})\); its transfer matrix and inverse both converge, so its limiting coefficient vector is nonzero. Reality gives two nonzero conjugate exponential coefficients. Since \(\rho=k|x|+O(|x|^{-1})\) and \(\eta=\arg x+O(|x|^{-2})\), the outgoing and incoming angular coefficients of \(u_\gamma\) are nonzero constant multiples of \(Y_\gamma\).

Suppose \(P(\partial)u_\alpha+Q(\partial)u_\beta=0\) on any chamber ball for constant complex polynomial operators. It holds on the whole native exterior. Translate by \(r_j\omega\) with \(r_j\to\infty,\ e^{ikr_j}=1\), rescale by \(\sqrt{r_j}\), and apply the relation distributionally to the locally uniform limiting fields. These are sums of the two exponentials \(e^{\pm ik\omega\cdot y}\) in the translated coordinate \(y\). Separating their coefficients yields
\[
 A_\alpha P(ik\omega)Y_\alpha(\arg\omega)
 +A_\beta Q(ik\omega)Y_\beta(\arg\omega)=0
\]
with nonzero constants \(A_\alpha,A_\beta\). Each restricted polynomial symbol is a Laurent polynomial in \(z\), so the nonrational quotient forces both symbols to vanish identically on the circle. Both operators are multiples of \(\Delta+k^2\), by polynomial division. This proves maximal derivative rank for every order.

Finally every field in this two-dimensional common space decays uniformly as \(O(|x|^{-1/2})\); a physical total for a unit-amplitude traveling plane has modulus tending uniformly to one. The two obstacles therefore give different full patterns at every direction. The example removes local linear differential identities, including ones chosen after examining the geometry and at arbitrarily high order, as a universal way to exclude the two-mode configuration. It leaves open the global question of which incoming angular singularities a pair of genuine walls can support.
