# Hull volume and spectrum constrain a one-wave rival in every dimension

Fix one traveling plane at wavenumber \(k>0\) in \(\mathbb R^n\), \(n\ge2\), with its full complex far field. Let \(D\) be a bounded regular closed sound-soft solid with connected exterior, and let \(H\) be any bounded closed convex body containing \(D\). Write \(H_t=\{x:\operatorname{dist}(x,H)<t\}\), and use the interior Dirichlet spectrum when writing \(\lambda_j(H)\). Suppose a matching compact rival \(K\) misses part of \(D\). For this one-sided statement \(K\) may be rough: replace it by its filling before testing \(D\not\subset K\) or taking its deficit.

For every \(t>0\) the rival satisfies
\[
 \sum_{j=1}^{3}\frac{(\lambda_j(H_t)-k^2)_+}{\lambda_j(H_t)+t^{-2}}
 \ \le\ \left(\frac{e k^2}{2\pi n}\right)^{n/2}
           |(\operatorname{conv}K\setminus K)\setminus H|.                 \tag{1}
\]
Thus a high third eigenvalue of the true enclosing body requires a positive volume of missing material in the *rival's* hull outside that body. In particular a convex rival must contain \(D\) whenever \(\lambda_3(H)>k^2\). No size or location bound on the rival is required.

## Why the discrepancy lies in the union of the two hulls

Let \(G\) be the unbounded common exterior. Every \(x\) outside \(H\cup\operatorname{conv}K\) has a ray to infinity missing both bodies. Strictly separate \(x\) from each body and choose a unit direction with nonnegative dot product against both outward separating normals. Such a direction exists also for opposite normals, by taking a perpendicular. The ray stays strictly on the side of \(x\) in each separation. Thus \(x\in G\).

Since \(D\) is regular closed and \(K\) is closed, \(D\not\subset K\) gives an open material ball of \(D\) in the exterior of \(K\). It belongs to a connected component \(C\) of \(E_K\setminus\overline G\), where \(E_K=\mathbb R^n\setminus K\). The preceding ray argument bounds \(C\) and puts \(C\setminus H\) in \((\operatorname{conv}K\setminus K)\setminus H\). The two real quadratures of the physical total of \(K\) are independent Dirichlet eigenfunctions on \(C\) at \(k^2\). Indeed the common field on \(G\) and its variational zero extension give the relative frontier zero condition and the \(H^1_0(C)\) restriction by component projection. Dependence would make one real plane quadrature tend to zero at infinity by continuation through \(E_K\) and decay of the outgoing field. The connected chamber therefore supplies its strictly lower ground state as a third independent mode. This argument only needs the open-ball discrepancy on the specified side. [Variational discrepancy construction](../finite-waves-for-arbitrary-regular-closed-solids.md) · [Distributional chamber injection](320-agreement-jet.md)

## The spectral sum for disjoint chambers

More generally, let \(C_1,\ldots,C_h\) be disjoint bounded open chambers with these three modes on each. No common native obstacle is needed for this estimate. Set \(O=\bigcup_i C_i\), and take on each component the normalized ground state and an orthonormal basis of the plane spanned by the two \(k^2\) quadratures. Regard their zero extensions as a \(3h\)-dimensional space \(V\) in the Dirichlet direct sum. The componentwise Dirichlet Laplacian \(L_O\) satisfies \(\|L_O v\|_2\le k^2\|v\|_2\) on \(V\). Let \(\ell_1\le\cdots\le\ell_{3h}\) be the eigenvalues of the mass form \(\int_{O\setminus H}|v|^2\) on this orthonormal space. They lie in \([0,1]\).

For \(t>0\) set \(\chi=(1-\operatorname{dist}(\cdot,H)/t)_+\). In the span of the first \(j\) mass eigenvectors every unit \(v\) satisfies \(\|\chi v\|_2^2\ge1-\ell_j\). Testing the component equations with \(\chi^2 v\) gives
\[
 \|\nabla(\chi v)\|_2^2
 =\Re\langle L_O v,\chi^2v\rangle+\int_O|\nabla\chi|^2 |v|^2
 \le k^2+t^{-2}\ell_j .
\]
The term with \(\nabla\chi\) only charges \(O\setminus H\). The zero-extended product belongs to \(H^1_0(H_t)\): one may approximate it in \(H^1\) by \((\chi-\varepsilon)_+v\), whose support stays compactly inside \(H_t\). If \(\ell_j<1\), multiplication by \(\chi\) is injective on this \(j\)-plane, so min–max bounds \(\lambda_j(H_t)\le(k^2+t^{-2}\ell_j)/(1-\ell_j)\). If \(\ell_j=1\) the resulting lower bound for \(\ell_j\) is automatic.

The trace \(\sum_j\ell_j\) is the integral over \(O\setminus H\) of the sum of squared basis functions. At almost every point of each component this density is bounded by \(e^{u k^2}K_{C_i}(u,x,x)\) for every \(u>0\), by spectral expansion of the Dirichlet heat kernel. Free-space domination bounds the diagonal by \((4\pi u)^{-n/2}\). As the chambers are disjoint this coefficient occurs just once. Set \(u=n/(2k^2)\) to obtain
\[
 \sum_{j=1}^{3h}\sup_{t>0}
     \frac{(\lambda_j(H_t)-k^2)_+}{\lambda_j(H_t)+t^{-2}}
 \ \le\ \sum_{j=1}^{3h}\ell_j
 \ \le\ \left(\frac{e k^2}{2\pi n}\right)^{n/2}|O\setminus H|.           \tag{2}
\]
Each \(j\) may use its own collar width because the mass form is independent of \(t\). With \(h=1\) the geometric inclusion proves (1). With \(h\) disjoint \(K\)-side discrepancies the same right side works with the first \(3h\) eigenvalues. [Diagonal heat bound on chamber trials](320-straight-segments.md)

There is a data-only use of (2). If a measured hidden set \(H_F\) contains the charged chambers, replace \(|O\setminus H|\) by \(|H_F\setminus H|\). Here \(H\) may be any chosen closed convex comparison body, whether or not it contains a candidate. In the finite-list theorem's wall class a list of \(N\ge2\) candidates has a path witnessing \(h\ge\lceil\log_2 N\rceil\) disjoint chambers in \(H_F\); use the first \(3\lceil\log_2 N\rceil\) terms. In particular, if the first three terms exceed the right side for \(H_F\), the list is a singleton. This application requires the path theorem in the relevant class. The one-sided pair result above only requires the variational discrepancy. [Disjoint chambers witnessing a finite-list path](../one-candidate-carries-a-finite-list-path.md)

## An explicit volume threshold independent of diameter

Suppose \(\lambda_3(H)\ge s^2k^2\) for some \(s>1\). If \(B_r(x_0)\subset H\) is an inball, convexity gives \(H_t\subset x_0+(1+t/r)(H-x_0)\), by adding \(tB_1\subset(t/r)(H-x_0)\) in centered coordinates. The Hersch–Protter inequality \(r\sqrt{\lambda_1(H)}\ge\pi/2\) then yields
\[
 \lambda_3(H_t)^{-1/2}
 \le (1+t/r)\lambda_3(H)^{-1/2}
 \le (sk)^{-1}+2t/\pi .
\]
This works for every bounded convex body in every dimension under consideration. [Brasco, *On principal frequencies and inradius in convex sets*](https://arxiv.org/abs/1808.09684)

Put \(a=1-s^{-1}\), take \(kt=\pi a/4\), and set \(q=4/(2-a)^2\). Then \(\lambda_3(H_t)\ge qk^2>k^2\). Keeping just \(j=3\) in (1) gives
\[
 |(\operatorname{conv}K\setminus K)\setminus H|
 \ \ge\ k^{-n}\delta_n(s),\qquad
 \delta_n(s)=\left(\frac{2\pi n}{e}\right)^{n/2}
       \frac{q-1}{q+16/(\pi^2 a^2)} .                                     \tag{3}
\]
The volume guarantee is positive for every \(s>1\). Near \(s=1\) the dimensionless fraction is asymptotic to \(\pi^2(1-s^{-1})^3/16\). It applies with \(|H_F\setminus H|\) as well when there is at least one charged chamber.

For two regular closed solids the argument can be applied in either order. It gives the following consequences for a fixed true \(D\).

- If \(\lambda_3(\operatorname{conv}D)>k^2\), no matching compact filling can be a proper subset of \(D\). For such a subset the \(K\)-side chamber would lie wholly in \(\operatorname{conv}D\), contradicting the three-mode test by zero extension.
- If \(\lambda_3(\operatorname{conv}D)\ge s^2k^2\), a matching filling with total deficit \(|\operatorname{conv}K\setminus K|<k^{-n}\delta_n(s)\) must contain \(D\). Any strictly larger matching **regular closed** solid has \(\lambda_3(\operatorname{conv}K)\le k^2\), by applying the preceding buried-subset test with \(K\) as reference.
- If also \(|\operatorname{conv}D\setminus D|<k^{-n}\delta_n(s)\), then **every distinct matching regular closed rival** has \(\lambda_3(\operatorname{conv}K)<s^2k^2\). Otherwise (3), applied with \(H=\operatorname{conv}K\) and with \(D\) paying the deficit, would force \(K\subset D\); the first consequence then gives equality. In particular one small-deficit true solid is unique throughout the class with the same hull spectral lower bound, regardless of each competitor's deficit.

The unrestricted-rival conclusion is the stated one-sided inclusion or spectral restriction. A larger rival whose hull has a sufficiently low third eigenvalue remains possible under these estimates. For general compact screens, invisible additions on zeros also prevent promotion of a one-sided statement to literal solid-set equality.
