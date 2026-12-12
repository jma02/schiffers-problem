# A dimension threshold for the volume where a real quadrature opposes its incident wave

Let \(U=e^{ikd\cdot x}+w\) be a candidate's physical total and fix a phase rotation \(\alpha\). Put \(u=\Re(e^{-i\alpha}U)\) and \(p_\alpha=\cos(kd\cdot x-\alpha)\). In spatial dimension \(n\ge4\), every sign domain of \(u\) inside a bounded disagreement chamber occupies more than
\[
                  \frac{\pi}{2}S_{n-1}^{(n-1)/2}\,k^{-n}             \tag{1}
\]
of the set \(\{u p_\alpha<0\}\). Here \(S_m\) is any valid homogeneous Sobolev constant in \(\|\nabla g\|_2^2\ge S_m\|g\|_{2m/(m-2)}^2\) on \(\mathbb R^m\). One explicit choice is \([m(m-2)|B_1^m|^{1/m}/(2(m-1))]^2\), by applying the Euclidean \(L^1\) Sobolev inequality to \(|g|^{2(m-1)/(m-2)}\) and using Cauchy–Schwarz.

The cost is independent of the size, location, and geometry of the disagreement. Both signs occur on each connected disagreement chamber. Indeed \(u\) is a nonzero Dirichlet mode by continuation to the prescribed traveling plane, and the independent physical quadratures put the ground state strictly below it. Thus the chamber spends (1) at least twice. On the tested set the scattered real quadrature has strictly larger modulus than the corresponding incident real quadrature. The sign test can be applied inside any guard containing the possible disagreement, including the bounded hidden set from the measured field. Near the standing wave's nodal planes the sign discrepancy alone need not have bounded support in the whole exterior. The projected sign test uses a different set from the full complex opposition \(\Re(e^{-ikd\cdot x}U)<0\). [Physical chamber construction](../one-chamber-nested-reduction.md) · [Full complex opposition estimate](../../finite-list/finite_list.tex) · [Relative quadrature mass](169-chamber-phase-mass.md)

## Axial leakage forces transverse binding

Take a positive Dirichlet state \(z\) on one sign domain \(D\), extended by zero. A sign change in the carrier takes care of a negative domain. Write \(x=(s,y)\), \(s=d\cdot x\), \(y\in\mathbb R^m\), \(m=n-1\), and let \(E=D\cap\{p_\alpha<0\}\). Denote the length of its section at \(y\) by \(\ell(y)\). If \(\ell(y)<\pi/k\), no interval in the section of \(D\) can cross a full unfavorable half-period. Each such interval consequently has length at most \(\pi/k+\ell(y)\). Sections whose interval lies entirely in the unfavorable set also obey this bound. The one-dimensional Dirichlet inequality therefore gives
\[
       \int |\partial_s z|^2\,ds\ge k^2(1-V(y))\int |z|^2\,ds,
\qquad V=\begin{cases}1-(1+k\ell/\pi)^{-2},&\ell<\pi/k,\\1,&\ell\ge\pi/k.\end{cases}
\]
Compact smooth approximation in \(H^1_0(D)\) justifies the sectional inequality also for irregular nodal boundaries. Set \(g(y)=\|z(\cdot,y)\|_{L^2(ds)}\). Taking the Hilbert-space norm is Lipschitz, so \(g\in H^1(\mathbb R^m)\) and \(\|\nabla g\|_2^2\le\|\nabla_y z\|_2^2\). Subtraction from the eigenfunction energy gives
\[
                  0<\|\nabla g\|_2^2\le k^2\int Vg^2.             \tag{2}
\]
Here \(0\le V\le1\) and \(V<2k\ell/\pi\) wherever \(\ell>0\). For \(m\ge3\), Hölder and the stated Sobolev inequality imply \(S_m\le k^2\|V\|_{m/2}\). But \(\|V\|_{m/2}^{m/2}\le\int V<2k|E|/\pi\). This proves (1).

## The two lower dimensions

* For \(n=2\), suppose the transverse projection fits in an interval of length \(L\). The sharp one-dimensional point-evaluation bound \(\|g\|_\infty^2\le (L/4)\|g'\|_2^2\) follows by integration from the two endpoints. Applying (2) gives \(|E|>2\pi/(k^3 L)\).
* For \(n=3\), let the transverse projection fit in a disk of radius \(R\), and put \(a=\min(\pi R^2,2k|E|/\pi)\). Then
  \[
             1\le \frac{k^2a}{4\pi}\left(1+\log\frac{4\pi R^2}{a}\right).       \tag{3}
  \]
  To prove it, solve \(-\Delta h=V\) with zero rim data on the transverse disk, extending \(V\) there by zero as needed. The ground-state transform using \(h+\epsilon\), followed by \(\epsilon\downarrow0\), gives \(\int Vg^2\le\|h\|_\infty\|\nabla g\|_2^2\). The disk Green kernel is bounded by \((2\pi)^{-1}\log(2R/|y-y'|)\). With \(V\le1\) of total mass at most \(a\), its convolution at any point is bounded by the integral of that kernel over a centered disk of area \(a\). Polar integration gives the coefficient in (3). One can first use a slightly larger reporting disk if the projection touches its boundary.

These orders cannot improve uniformly for scalar sign domains. In the plane take the positive rectangular ground state of \((-\pi/2,\pi/2)\times(0,L)\), of frequency \(k_L=\sqrt{1+\pi^2/L^2}\). Its sign opposition to \(\cos(k_Ls)\) lies in strips of total area \(O(L^{-1})\). Rescaling fixes the frequency at one. In three dimensions the following construction gives a positive ground state of frequency exactly one with \(|E|=O(1/\log R)\) as \(R\to\infty\).

Choose a nonnegative, nonzero smooth bump \(b\le1\) in the unit transverse disk, and take the room
\[
          |y|<R,\qquad |s|<\tfrac\pi2(1+t b(y)),\quad 0\le t\le\epsilon.
\]
At \(t=0\) its ground energy exceeds one by separation of variables. At \(t=\epsilon\) use the Dirichlet trial \(\chi(y)\cos(s/(1+\epsilon b(y)))\). Choose \(\chi=1\) on the unit disk and \(\chi=\log(R/|y|)/\log R\) on \(1<|y|<R\). Its transverse energy outside the bump is \((\pi/2)2\pi/\log R\). On the bump the axial energy minus mass equals \((\pi/2)\int[(1+\epsilon b)^{-1}-(1+\epsilon b)]\), at most \(-c\epsilon\). The transverse cost there is \(O(\epsilon^2)\), by differentiating the cosine on the bounded axial interval. Taking \(R=\exp(C/\epsilon)\) with fixed sufficiently large \(C\) puts the first eigenvalue below one. A smooth axial change of variable gives continuity in \(t\), so an intermediate room has first eigenvalue exactly one. Its positive ground state opposes \(\cos s\) only inside the two bulges of combined volume \(O(\epsilon)\). This proves the claimed logarithmic order and explains why (1) starts in spatial dimension four.

For the complex outgoing scattering problem the plane fixes two independent quadratures. Even when these are exactly orthogonal and of equal norm, a smooth local chamber in two or three dimensions can confine the entire superunit excursion to arbitrarily small volume next to its wall. The construction below addresses the rank as well as the geometry. [Balanced doublet construction](175-balanced-chambers.md)
