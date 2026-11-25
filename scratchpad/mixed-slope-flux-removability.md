# Transverse variation of a finite-area wall correspondence

Let \(S_1,S_2\) be compact subsets of the Riemann sphere of zero one-dimensional Hausdorff measure. Let \(A\) be a relatively closed pure analytic curve in \((\mathbb P^1\setminus S_1)\times(\mathbb P^1\setminus S_2)\), with nonconstant coordinates on each component and finite product spherical area. The following extension test permits unbounded valence in both coordinates. It uses only the variation of the local inverse branches over the second coordinate.

Work on a bidisk with a relatively compact first-coordinate chart \(U\subset\mathbb P^1\setminus S_1\) and any second-coordinate chart \(D\). At regular ordinary \(w\), put
\[
 J_U(w)=\sum_{z_j(w)\in U}|z'_j(w)| .
\]
Use fixed smooth metrics, or Euclidean metrics on nested compact subcharts. The finite area formula gives local integrability by \(2|z'_j|\le 1+|z'_j|^2\). A countable set of branch values can be discarded. Suppose that locally around each point of \(U\times(S_2\cap D)\) there are cutoffs \(0\le\chi_\ell\le1\) of the second coordinate, equal to one near the exceptional set in a smaller chart and supported in shrinking neighborhoods there, with
\[
              \int_D J_U |\nabla\chi_\ell|\,dA\longrightarrow0 .            \tag{1}
\]
It suffices to impose (1) on compactly supported test patches, taking all integrals on slightly larger charts. Then \(A\) extends to a compact algebraic curve in \((\mathbb P^1)^2\).

To prove this, define the current \(T\) by integration over the ordinary curve with unit multiplicity and complex orientation, extending by zero mass over \(S_2\). It is a locally rectifiable positive current of bidimension \((1,1)\). For a smooth compactly supported test form \(f(z,w)\,dw\), the fiber sum \(B(w)=\sum_j f(z_j(w),w)\) has finite \(L^1\) norm by finite area. Its classical derivatives on regular sheets are bounded in absolute sum by a constant times the local sheet count plus \(J_U\), both integrable. On ordinary base disks only finitely many proper Weierstrass root families are active locally, by compactness of the support in the ordinary first chart. On almost every horizontal and vertical coordinate line the support-local sums are smooth locally along the line after excluding the countably many branch values and the projections of the zero-length set \(S_2\). One-dimensional integration by parts and Fubini give the expected distributional derivatives on the full disk, with \(B\in W^{1,1}\). Consequently
\[
                   T\big(d(f\,dw)\big)=\int_D d(B\,dw)=0 .
\]
Complex conjugation gives the same assertion with \(d\bar w\). This step requires no bound on the concentration of the sheet count near \(S_2\).

For the remaining test forms \(f\,dz\), apply ordinary closedness to \((1-\chi_\ell)f\,dz\). The term with \(d\chi_\ell\wedge dz\) is bounded by \(C\|f\|_\infty\int J_U|\nabla\chi_\ell|\), since pulling back \(dz\) to each regular sheet gives \(z'_j dw\). Finite area and dominated convergence handle the term with \((1-\chi_\ell)d(f\,dz)\). This proves \(T(d(f\,dz))=0\), and conjugation again treats \(d\bar z\). Local Lipschitz cutoffs are admissible by regularization supported in the same ordinary region when testing \((1-\chi_\ell)f\,dz\), or by Stokes for Lipschitz forms on the local analytic chain. Thus \(T\) is closed across every tested horizontal fiber. King's theorem for closed positive locally rectifiable currents makes its support an analytic curve. The support equals the closure of \(A\) there since the current has positive mass near every ordinary curve point and was extended by zero mass. [King, *The currents defined by analytic varieties*](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6119-11511_2006_Article_BF02392053.pdf) · [Harvey and Shiffman, Theorem 2.3](https://math.jhu.edu/~shiffman/publications/10%20holomorphic%20chains%201974.pdf)

There is now a finite-area analytic curve over \(\mathbb P^1\setminus S_1\) with compact companion sphere. The projection is proper and has no entire fiber component. Its degree is finite and constant on the connected base. The holomorphic multiset coefficient map of its roots has finite Dirichlet energy. It fills \(S_1\) by linewise Sobolev extension and weak-holomorphic regularity, yielding the compact analytic curve and hence algebraicity by Chow's theorem. [Finite energy of the multiset map and the extension proof](finite-area-wall-continuation.md)

A sufficient instance of (1) is \(J_U\in L^p_{\rm loc}\) near the exceptional second coordinates, with \(1<p<\infty\) and \(\dim_H S_2<2-p'\), where \(p'=p/(p-1)\). Cover the exceptional compact in the test patch by disks of arbitrarily small radii with \(\sum r_i^{2-p'}\) arbitrarily small. Take the maximum of Lipschitz disk cutoffs supported in the doubled disks. Its gradient's \(p'\)-power integral is at most the sum of those for the individual cutoffs, bounded by \(C\sum r_i^{2-p'}\). Hölder's inequality proves (1). For a fixed power oval the convergence of its finite alphabet contraction sum persists after reducing the exponent slightly below one. Thus the measured set has Hausdorff dimension bounded by a number \(d<1\), including its countable isolated marks. Every \(p>(2-d)/(1-d)\) gives an explicit sufficient integrability exponent. The one-algebraic-arc theorem then identifies the physical component. [Power-oval contraction sum](finite-area-wall-continuation.md) · [Algebraic-arc rigidity](power-ovals-single-algebraic-arc.md)

In fact \(p=4\) works for every power oval of degree \(m\ge3\) in that family. Write \(D_j=2b\sin(\pi j/m)\), \(b>m\), for the distance to a primary disk center \(j\) positions away. Its minimum exceeds \(3\sqrt3\) since \(m\sin(\pi/m)\) increases for \(m\ge3\). The \(s\)-dimensional cylinder sum is bounded at \(s=2/3\) by
\[
 \sum_{j=1}^{m-1}(D_j-1)^{-2s}
 \ \le\ \frac{2\zeta(2s)}{[2\pi(1-1/(3\sqrt3))]^{2s}} <1 .
\]
Indeed the partial fraction identity for \(\csc^2\) gives \((2m\sin(\pi j/m))^{-2}=(2\pi)^{-2}\sum_{k\in\mathbb Z}(j+km)^{-2}\). Raise to the power \(s<1\) and use subadditivity, then sum all nonzero residue classes. For the strict inequality use \(\zeta(4/3)<1+\int_1^\infty x^{-4/3}dx=4\) and \([2\pi(1-1/(3\sqrt3))]^{4/3}>8\). The sum remains less than one for some \(s<2/3\) by continuity. The cylinder covering thus shows \(\dim_H S_2<2/3=2-4/3\), as required by the cutoff proof.

Conversely, a finite-area competing arc failing that classification must have a pair with ordinary first coordinate and exceptional second coordinate where the extended current has a boundary. In every small neighborhood of such a point one can choose a compactly supported test \(f\,dz\) (or its conjugate) with nonzero boundary pairing. Taking cutoffs that fall from one to zero between distances \(\varepsilon/2\) and \(\varepsilon\) from \(S_2\) gives, for suitable \(c>0\) depending on the test, at every sufficiently small scale,
\[
    \int_{\{\varepsilon/2<\operatorname{dist}(w,S_2)<\varepsilon\}\cap D}
                J_U(w)\,dA(w)\ \ge c\varepsilon .
\]
Here area controls the term supported near \(S_2\) that contains \(df\). This quantitative necessity is compatible with finite area alone. Whether every finite-area correspondence across uncountable zero-length exceptional sets automatically has vanishing weighted flux remains open in this argument.
