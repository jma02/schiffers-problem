# Where a distant wall can lie for one prescribed plane wave

Let a planar sound-soft obstacle fit in a closed disk of radius \(R\). The incident plane, the shape, the number of solid components and the wall regularity constants can all vary. The class is the bounded one-sided \(C^{1,\mathrm{Dini}}\) obstacles with connected exterior. Write \(A=\max(1,kR)\), let \(L\) be the number of obstacles giving its exact complex far field, and let \(H_F\) be the complement of the unbounded component of the nonzero total field. This component is the same for every candidate. Uniformly over the class,
\[
        k^2 |H_F|=o(A^6),\qquad \log_2 L=o(A^6)\qquad(A\to\infty).
\]
A geometric restriction helps explain the gain. Center the native disk at the origin. For every \(\eta>0\), at distances \(k|x|\ge\eta A^4\), **every nonisolated zero of the native field is within angle \(C_\eta/A^2\) of the incident propagation direction** for all sufficiently large \(A\). Thus at those distances bounded fluid chambers and matching solid interiors can only occur in the same narrow forward sector. Isolated pressure zeros can occur elsewhere. No rate for the little-o or value of \(C_\eta\) is asserted. [All-size coefficient bound](191-all-size-planar-list.md) · [Explicit sixth-power bound](194-current-area.md)

## The field at distances comparable to the enclosing radius

Use dimensionless coordinates, take \(k=1\), and let \(d=(1,0)\). Write \(U=p+w\) with \(p=e^{ix_1}\). The all-size estimate gives \(m=64\lceil(64A)^2\rceil\), \(G=64(m+1)^2\), \(H_F\subset B_G\) and \(\sum |b_n|^2\le Cm\) for the outgoing Hankel coefficients. We can therefore replace \(A^2\) by \(m\) and work on \(\eta m^2<r<Bm^2\), where \(B\) is fixed greater than \(G/m^2\).

For any sequence \(m\to\infty\) and any sequence of angles \(\theta_m\), set
\[
 t=r/m^2,\quad u=m(\theta-\theta_m),\qquad W_m(t,u)=e^{-ir}w(r,\theta).
\]
On compact rectangles with \(t>0\) these envelopes have uniform first derivative bounds. After passage to a subsequence they converge locally uniformly to
\[
 W(t,u)=t^{-1/2}\int_{-1}^1 a(v)\exp\{ivu+iv^2/(2t)\}\,dv,
 \qquad a\in L^2([-1,1]).
\]
Indeed the radial Hankel estimate in the [angular-shadow proof](192-angular-shadow.md) gives, for \(|n|\le m\), \(\sqrt r\,e^{-ir} H^{(1)}_{|n|}(r)=c_{|n|}e^{i(n^2-1/4)/(2r)}+O_\eta(m^{-2})\), with \(c_l=\sqrt{2/\pi}\exp[-i(l\pi/2+\pi/4)]\). The same energy calculation bounds the radial derivative of the unphased error by \(O_\eta(m^{-2})\), hence after rephasing its radial derivative is still \(O_\eta(m^{-2})\). This suffices for a uniform bound on \(\partial_t W_m\), since \(\sum_{|n|\le m}|b_n|\le Cm\), \(\sqrt r\asymp m\), and \(\partial_t=m^2\partial_r\). For \(\partial_u\), each angular derivative contributes a factor of magnitude at most one. The higher orders contribute exponentially little even after these differentiations. In (4) of the coefficient proof, the scalar majorant at \(m+1\) is at most \(2^{16}cN^2[128(c/N)^3]^N\), with \(N=m/4\) and \(c/N\le1/1024\). Successive majorants including the Hankel factors have ratio below one half. The derivative recurrence gives \(|H'_n-iH_n|\le(2+n/r)|H_n|\) for positive orders, which pays only a polynomial factor.

For the limit, distribute the weights \(c_{|n|} b_n e^{in\theta_m}\) on mesh intervals of width \(1/m\) centered at \(n/m\). The resulting step densities are uniformly bounded in \(L^2([-2,2])\), and any weak limit is supported on \([-1,1]\). Integrating against the displayed exponential differs from the weighted Riemann sum by \(O(1/m)\) on each compact rectangle. Weak convergence and the uniform derivative bounds yield the asserted local uniform convergence. At every fixed \(t>0\), \(W(t,\cdot)\) is entire and tends to zero on the real axis at both ends by the Fourier integral formula.

## A zero wall away from the forward sector cannot persist

Suppose there were nonisolated zeros with \(t_m\in[\eta,B]\) and \(m\,\mathrm{dist}(\theta_m,2\pi\mathbb Z)\to\infty\). Pass to \(t_m\to t_0\). At a zero \(|W_m(t_m,0)|=1\), so there is a rectangle of fixed width about \((t_m,0)\) on which \(|W_m|\ge1/2\). There choose a real-analytic phase \(\arg W_m\). Its first derivatives are uniformly bounded. Zero pressure requires both unit modulus and
\[
 \Phi_m(t,u)=m^2t[1-\cos(\theta_m+u/m)]+\arg W_m(t,u)=(2j+1)\pi.
\]
Write \(D_m=m\,\mathrm{dist}(\theta_m,2\pi\mathbb Z)\). Throughout a slightly smaller rectangle \(\partial_t\Phi_m\ge cD_m^2-C\) and \(|\partial_u\Phi_m|\le C(1+D_m)\). The phase level through \((t_m,0)\) is therefore a real-analytic graph \(t=T_m(u)\) across an interval \(|u|<\delta\) independent of \(m\). Its slope is \(O(1/D_m)\), so it converges uniformly to the constant \(t_0\). For each fixed \(m\), zeros accumulating at \((t_m,0)\) have the same phase integer eventually. Their distinct points on this graph force the real-analytic function \(|W_m(T_m(u),u)|^2\) to equal one throughout that interval. Thus \(|W(t_0,u)|^2=1\) on an interval, hence on the entire real axis. Decay of \(W(t_0,\cdot)\) gives a contradiction.

Outside the resulting forward sector, the region \(r>\eta m^2\) is connected to infinity even after removing its isolated zeros. For example, a compact path in this open region meets a locally finite zero set, around which it can be perturbed. The bound beyond \(G\) removes any outer endpoint issue. Thus every nonzero fluid point there belongs to the unbounded chamber. The open interiors of matching solids lie outside that chamber; an open disk cannot consist of isolated zeros. The assertion for closed solid boundaries follows by approximation with interior points, using a slightly smaller \(\eta\) at a radial endpoint.

## Outgoing current in the forward sector

Let \(D_b\) be the union of all bounded nonzero chambers of the native field, and let \(J=\Im(\overline U\nabla U)\). The Dirichlet equation on each chamber implies \(\operatorname{div}(\mathbf1_{D_b}J)=0\) in distributions by testing with a real smooth multiplier times the chamber field. Outside the native disk \(H_F\) and \(D_b\) agree up to area zero. The [current bound](193-radial-current.md) gives \(|H_F|=O(m^3)\). Put \(s=r+d\cdot x\). In the annulus \(\eta m^2/4\le r\le Bm^2\) the envelope bounds just proved imply
\[
 |\nabla w-i e_r w|\le C_\eta/m,\qquad
 J\cdot\nabla s=(1+d\cdot e_r)|U|^2+
       \Im\{\overline U(e_r+d)\cdot(\nabla w-i e_r w)\}.
\]
The derivative estimates here are uniform also in the angle center. Test the restricted current with \((s-\eta m^2/2)_+\), made compactly supported beyond \(G\). Smooth approximation permits this Lipschitz test. On its active part inside \(B_G\), \(r\ge\eta m^2/4\) and \(1+d\cdot e_r=s/r\ge\eta/(2B)\). Cauchy–Schwarz therefore gives
\[
 \int_{D_b\cap\{s>\eta m^2/2\}} |U|^2
       \le C_\eta m^{-2}|H_F|=O_\eta(m).
\]
All bounded chambers with \(r>\eta m^2\) lie in the active forward sector, with \(|u|=|m\theta|\le C_\eta\). On this fixed rectangle the rephased incident field converges uniformly to \(e^{-itu^2/2}\). The total envelope has limit \(V=e^{-itu^2/2}+W(t,u)\). Its zero set has two-dimensional measure zero: for each fixed \(t\), it is analytic in \(u\), and \(|W|\to0\) while the incident term has unit modulus. Physical area is \(m^3t\,dt\,du\). The preceding integral divided by \(m^3\) tends to zero. On any set where \(|V|\ge\epsilon>0\), uniform convergence forces the scaled chamber area to tend to zero as well. Letting \(\epsilon\downarrow0\) treats the whole rectangle. This subsequence argument proves uniformly that \(|H_F\setminus B_{\eta m^2}|=o_\eta(m^3)\) for each fixed \(\eta>0\).

## Returning to the inner radii

Take \(Q=4(m+1)\), \(R_*=\eta m^2\). For fixed \(\eta\) and large \(m\), test the bounded-chamber current with \((d\cdot x)\chi(r)\), where \(\chi\) rises from zero to one on \([Q,2Q]\), equals one through \(R_*\), and falls to zero on \([R_*,2R_*]\). The gradient of the test is bounded by an absolute constant. On the inner transition, Cauchy–Schwarz and the angular mean-square bound \(\int |w(r,\theta)|^2d\theta\le Cm/r\), together with the Helmholtz cutoff gradient estimate, give \(\int |J|=O(m^2)\). On the outer transition \(|J|\le C_\eta\) by the envelope bounds, and its area in the chambers is \(o_\eta(m^3)\). In the middle annulus the test gradient equals \(d\). Put \(X=|D_b\cap\{2Q<r<R_*\}|\). The scattered energy there is at most \(E=Cm(R_*+1)\) by radial integration and the same gradient estimate. Expanding \(J=d+\Im(\bar p\nabla w+\bar w\nabla p+\bar w\nabla w)\) gives
\[
 X\le C m^2+o_\eta(m^3)+C\sqrt{XE}+CE.
\]
Here the constants outside the little-o are absolute. Absorb the square-root term. Since the inner disk has area \(O(m^2)\), we obtain \(\limsup |H_F|/m^3\le C\eta\) for every \(\eta>0\), proving the claim. The list estimate follows because one matching field has at least \(\lceil\log_2 L\rceil\) disjoint bounded chambers, each of area at least \(2\pi j_{0,1}^2\) at unit wavenumber.

The argument leaves open how far a thin forward chamber can extend. It improves the count for the entire list in the large-size limit. It does not by itself exclude even the last pair at a specified finite radius.
