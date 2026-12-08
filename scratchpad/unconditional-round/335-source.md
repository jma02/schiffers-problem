# A signed test for the frozen wall source and what an exterior intensity scan determines

Fix a unit traveling plane \(p(x)=e^{ikd\cdot x}\), \(k>0\), in dimension \(n\ge2\). A matched inner solid must pass a positivity test on the conormal of the proposed outer solid. The test uses one prescribed receiver, and its density at a match is exactly the intensity trapped between the two walls. Every failure produces both signs on a fixed sequence of exterior points. The same sequence, using the ordinary total pressure alone, characterizes equality of the original complex far-field columns from *scalar total intensities*. The sequence and all its receiver positions can be chosen before either obstacle is specified.

## A susceptibility with a known sign on both sides of the outer wall

Let \(K\subset W\) be compact regular closed sound-soft solids with connected exteriors. No size bound or positive wall separation is needed. Use variational zero extensions \(T_K,T_W\) of their physical totals, and set \(L=-\Delta-k^2\). In the exterior \(E_K\) form the compact source \(f=-L T_W\) using test functions with zero Dirichlet values on \(K\). On a smooth exposed face of \(W\) this is its physical conormal, with normal pointing out of the solid. In particular only the proposed outer wave and the inner geometry are needed for the source. Let \(V\) be the outgoing solution in \(E_K\) for the **conjugate** source \(\bar f\), with zero Dirichlet values on \(K\). Define
\[
                         M(x)=U_K(x,d)V(x),\qquad x\in E_K.                 \tag{1}
\]
The product is bilinear. At a match it satisfies the exact equality, almost everywhere,
\[
                         M=\mathbf1_{W\setminus K}|U_K(\cdot,d)|^2.       \tag{2}
\]
In fact \(U_K-T_W\) is the outgoing solution for \(f\) in \(E_K\), by linearity, the common incident wave and the zero trace of \(T_W\) on \(K\). Its restriction to \(E_W\) is the difference of the two physical fields. If their columns agree, this solution is compactly supported, so its complex conjugate is also outgoing and equals \(V\). Conversely, if \(V\) has zero far field, Rellich makes it zero on \(E_W\). Its complex conjugate then gives the compact outgoing solution for \(f\), proving a match. This argument uses variational sources even at contacts. At a crossing it applies to each original solid against their filled union, which itself gives the common field at a match. [Variational filled-union argument](../one-chamber-nested-reduction.md) · [Frozen sources on freed faces](324-crossing.md)

For a real compactly supported smooth test \(g\) in \(E_K\), keep \(\bar f\) fixed and let \(a(t,\omega)\) be its outgoing amplitude in the Dirichlet background \(L+t g\) on \(E_K\). If \(c_{n,k}\) is the outgoing far coefficient of the free point source, then
\[
               -c_{n,k}^{-1}\partial_t a(0,-d)=\int g(x)M(x)\,dx.        \tag{3}
\]
Indeed the resolvent equation gives the derivative field \(-R_K^+(g V)\). For a compact volume load the far-field Green kernel at \(-d\) is \(c_{n,k}U_K(x,d)\), by the bilinear Green identity. The local resolvent Neumann series justifies differentiation at zero. Consequently the normalized scalar in (3) is nonnegative real for *every* nonnegative test at a match. It is strictly positive if the test is positive somewhere in the open discrepancy and vanishes outside it, since the total cannot vanish on a fluid ball. It vanishes for exterior tests. This is a local density statement, distinct from the integrated optical identity \(\|A_K q\|_2=\|A_K\bar q\|_2\) and the integral over frequency of frozen-source radiation. It can be evaluated directly from (1) for two proposed geometries. A physical measurement of (3) would require the frozen source and a change in the medium. [Optical splitting for the conjugate source](91-boundary-work.md) · [Frozen-source spectral sum](116-delay.md) · [Green reciprocity](331-source-column.md)

## A Fourier test in every neighborhood of zero spatial frequency

Extend \(M\) by zero inside \(K\), and use \(\widehat v(\xi)=\int e^{-ix\cdot\xi}v(x)\,dx\), in the distribution sense. The following are equivalent:

1. \(K,W\) give the same original column.
2. \(\widehat M\) is a locally finite complex measure on **some** neighborhood of zero.
3. \(\widehat M\) is an entire function of exponential type, positive definite on the real frequency space.

In the matched case its value at zero is the trapped mass. For a proper nesting, \(\widehat M(i\tau e)\) also gives the support function of the closed convex hull of the open discrepancy. More precisely for each real unit \(e\),
\[
 \lim_{\tau\to\infty}\tau^{-1}\log\widehat M(i\tau e)
                  =\sup_{x\in W^\circ\setminus K}e\cdot x .
\]
Indeed (2) is a positive compactly supported density, and has positive mass in every fluid ball in the discrepancy. Upper and lower exponential bounds follow by integrating over its full support and over a ball within any fixed distance of the supporting plane. The boundary of a rough solid can have positive measure: here \(T_W=0\) quasi-everywhere on \(W\), and \(W=\overline{W^\circ}\) ensures that any \(x\in W\setminus K\) is approached by open discrepancy points. Thus the same support function results.

Here is the converse, including the singularity that detects failure. Choose a smooth radial cutoff \(\chi\) which is zero on a ball containing \(W\) and one near infinity. Let \(b=L(\chi V)\), a smooth compact annular source. For \(|\xi|<2k\) there is a smooth function \(B\) such that
\[
 \widehat M(\xi)=
   \frac{\widehat b(\xi-kd)}{|\xi-kd|^2-k^2-i0}+B(\xi).                 \tag{4}
\]
The shifted pole is the Fourier transform of \(p\chi V\), by the outgoing free resolvent. To see why the remainder is smooth there, remove compactly supported terms and write the remaining product of the two outgoing fields \(U_K-p\) and \(V\) as \(r^{1-n}e^{2ikr}a(r,\omega)\). The amplitude and its angular derivatives satisfy \(\partial_r^j a=O_j(r^{-j})\). These symbol estimates follow to every finite order from the outgoing fundamental solution expansion with source in a fixed compact set, using smooth cutoff sources for both waves. In polar coordinates the radial Jacobian cancels \(r^{1-n}\); the Fourier phase becomes \(r(2k-\omega\cdot\xi)\). On every compact subset of \(|\xi|<2k\) its radial derivative is bounded away from zero. Integrating by parts to arbitrary order with a cutoff at infinity (or on dyadic annuli) gives smoothness, including after any frequency derivatives.

If \(V\) radiates, its far field \(c_{n,k}\widehat b(k\omega)\) is analytic and cannot vanish on any open angular cap. Each neighborhood of zero thus contains a patch of \(|\xi-kd|=k\) on which the numerator is bounded away from zero. The density off that hypersurface has a nonintegrable absolute value proportional to the inverse of the normal distance. Adding \(B\) cannot turn it into a locally finite measure. If \(V\) has zero far field the first section gives the match. This proves the criterion.

There is a related recovery directly from the **unaltered one-plane total intensity** \(I=|p+w|^2-1\), where \(w\) is the physical scattered wave. One can use any locally integrable completion of \(I\) inside a reporting ball, keeping the exterior readings fixed. Given the spatial Fourier distribution of this intensity restricted to *any* ball about zero, the full original complex far field is determined. Indeed put \(b_w=L(\chi w)\). Near a point \(\xi_0=k\omega-kd\ne0\) of \(|\xi+kd|=k\), the only nonsmooth term of \(\widehat I\) is
\[
                  \frac{\widehat b_w(\xi+kd)}{|\xi+kd|^2-k^2-i0}.
\]
The conjugate cross term is on the opposite shifted sphere \(|\xi-kd|=k\), which meets the first sphere only at zero. The squared outgoing term \(|w|^2\) has a Fourier transform smooth away from zero: its exterior amplitude has Cartesian derivatives of order \(\alpha\) bounded by \(O(r^{1-n-|\alpha|})\) after the radial oscillations cancel. Repeated integration by parts in the direction of \(\xi\) proves the claim locally away from zero. The arbitrary compact completion adds a smooth transform. Consequently \((|\xi+kd|^2-k^2)\widehat I\) has a smooth representative near \(\xi_0\) whose value there is exactly \(\widehat b_w(k\omega)\). Multiplying by \(c_{n,k}\) recovers the complex far pattern on a punctured cap about \(d\); analytic continuation gives the rest. For an individual nonempty solid the limiting residue at \(\omega=d\) is nonzero by the optical theorem: the plane has no zeros and hence a nonzero scattered field, whose positive total scattered power appears in the forward coefficient. For a difference of two columns the leading forward residue can cancel; recovery still uses the entire punctured cap. This is a distributional statement for spatial data extending to infinity at the *one physical wavenumber* \(k\). A finite observation window would remove the pole. [Forward optical identity](20-source-cancellation.md)

## One prescribed sequence tests the converse

Choose an observation axis \(\omega_*\perp d\), an orthonormal tangent frame \(e_1,\ldots,e_{n-1}\) there, and positive weights \(a_1,\ldots,a_{n-1}\) linearly independent over the rationals (in the plane take \(a_1=1\)). For \(kr>e\) set
\[
 t=(\log(kr))^{-1},\quad s_j=t^{a_j},\quad
 \omega(r)=\frac{\omega_*+\sum_j s_j e_j}{(1+\sum_j s_j^2)^{1/2}},
 \qquad X(r)=r\omega(r),\qquad h=\frac{2\pi}{3k}.
\]
Let \(r_i\to\infty\) be *any* prescribed sequence, however sparse. Use three receivers per block at \(X(r_i+\ell h)\), \(\ell=0,1,2\).

If the two columns differ, the three real parts of \(M\) have both signs in **every sufficiently distant block**. More precisely, for some \(c>0,\ q\ge0\) depending on the pair, with \(p_0=(n-1)/2\),
\[
 \max_{\ell=0,1,2}\Re M(X(r_i+\ell h))
      \ \ge\ c r_i^{-p_0}(\log(kr_i))^{-q},\qquad
 \min_{\ell=0,1,2}\Re M(X(r_i+\ell h))
      \ \le\ -c r_i^{-p_0}(\log(kr_i))^{-q}.                            \tag{5}
\]
Thus even the eventual nonnegativity of the real readings on this single scan is equivalent to a match. The quantitative estimates are pair-dependent. A strictly negative point also yields a strictly negative test in (3) by taking a nonnegative smooth bump in a sufficiently small neighborhood.

To prove this, let \(v\) be any nonzero exterior outgoing wave with nonzero far pattern \(A\). The pattern is real analytic in the tangent coordinates above, by the compact-surface representation. There are \(C\ne0\) and \(q\ge0\) such that
\[
              A(\omega(r))=C(\log(kr))^{-q}(1+o(1)).
\]
Indeed the Taylor monomials in \(s\) have weights \(a\cdot\beta\). Distinct multiindices have distinct weights and there are finitely many below any bound. Choose the least weight with nonzero coefficient. Taylor expansion to a total degree \(N\) with \((N+1)\min a_j>q\) controls the rest. The uniform outgoing expansion \(v(r\omega)=r^{-p_0}e^{ikr}[A(\omega)+O(r^{-1})]\) therefore gives this same leading coefficient on the scan, even at a high-order angular zero.

Apply this to \(v=V\), which has a nonzero far pattern precisely when the bodies differ in the original column. Since \(U_K=p+O(r^{-p_0})\), the scaled product in (1) equals \(C\exp(i\phi_+(r))+o(1)\), with \(\phi_\pm(r)=kr(1\pm d\cdot\omega(r))\). Both phases satisfy \(\phi_\pm'(r)\to k\), because \(d\cdot\omega(r)\to0\) and \(r\omega'(r)\to0\). Successive samples within a block rotate the leading complex number by \(2\pi/3+o(1)\). Among three equally spaced directions at least one real projection is at least \(|C|/2\), and one is at most \(-|C|/2\). This proves (5).

## The same receivers on the original plane alone

For **any** two bounded sound-soft obstacles with standard exterior solutions at \(k,d\), let \(D(x)=|U_1(x,d)|^2-|U_2(x,d)|^2\) on their common exterior. Equality of their original full complex columns is equivalent to \(D\ge0\) throughout every sufficiently distant receiver block above. It is also equivalent to \(D\le0\) there, or to equality at just the first **two** points on infinitely many blocks. In fact on unequal columns (5) holds for \(D\) with its own \(c,q\).

To see this, take \(v=U_1-U_2\), an outgoing field with far pattern \(F_1-F_2\). In the unequal case write \(w_2=U_2-p\). Then
\[
  D=2\Re(\bar p\,v)+2\Re(\bar w_2 v)+|v|^2 .
\]
The first term has scaled leading value \(2\Re(C e^{i\phi_-(r)})\), and the others tend to zero after the same scaling, since \(w_2,v=O(r^{-p_0})\). The three phases give both signs again. The first two have angular separation tending to \(2\pi/3\), so they cannot both have small absolute projections: \(\max(|\cos s|,|\cos(s+2\pi/3)|)\ge1/2\). At equality Rellich gives identical fields on the unbounded common exterior. The result concerns interference with the known plane in the *total near field*. Classical holographic results recover fields from continuous intensity data on lines or planes; the sequence here uses a drifting angle and arbitrarily sparse radial blocks. [Novikov, three-dimensional ray and plane data](https://arxiv.org/abs/2310.11127) · [Nair and Novikov, two-dimensional line data](https://arxiv.org/abs/2408.08326)

There is also a scan with every pair of successive receivers arbitrarily far apart. Given arbitrarily spaced remote windows \([r_j,r_j+4\pi/k]\), choose one \(s_j\) in each with \(\phi_-(s_j)=2\pi j/3\bmod 2\pi\). Such choices exist eventually because \(\phi_-'\to k\). The normalized intensity differences along the three index classes have limits \(2\Re(Ce^{2\pi i\ell/3})\), \(\ell=0,1,2\). Two of these limits have opposite strict signs. Hence even a single phase-scheduled reading per window characterizes column equality by eventual pointwise ordering. There is no upper bound on the spacing of the windows.

In particular these scalar readings preserve the full original one-wave candidate fiber. They supply no additional ability to distinguish two obstacles whose original complex columns already agree. No uniform precision or range for the sign test is claimed. For general outgoing sources the inverse-log exponent can be arbitrarily large: transverse derivatives of order \(m\) of a free point source have far pattern proportional to \((e_1\cdot\omega)^m\), with leading weight \(m a_1\) on this scan.
