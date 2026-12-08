# A possible last chamber must occupy a definite part of the native disk

Use the wall class of the planar two-candidate theorem and normalize \(k=1\) and incident amplitude one. A disk of radius \(a=2.367\), centered at the origin, contains the true solid. If a distinct unrestricted rival exists, write \(C\) for the bounded complex-nonzero chamber of the native field \(U=u+iv\) in the certified polygon \(Q\). There are constants \(h,d,m,\epsilon,\sigma,\ell>0\), uniform over this class, with the following properties.

* The same component \(D\) of \(\{|U|>\epsilon\}\cap C\) that joins the two opposite caps beyond projection \(3.10\) has area at least \(m\) in \(\{|x|<2.30-d,\ |U(x)|>h\}\).
* Choose one such point \(x\) and write \(\alpha=\arg U(x)\). One connected component \(F\subset D\) of \(\{\Re(e^{-i\alpha}U)>\epsilon\}\cap C\), containing \(x\), satisfies on **every** centered circle of radius \(2.30\le s\le2.38\)
  \[
   \mathcal H^1\{y\in F\cap\partial B_s:\Re(e^{-i\alpha}U(y))>\sigma\}\ \ge\ \ell. \tag{1}
  \]

Consequently the occupied length cannot tend to zero on an intermediate circle inside the native reporting disk. The connected positive component and its real clock are the same for all the circles. Earlier results force an open arc of the chamber on each circle and a positive-pressure path between the caps. They also give definite area of each real sign *outside* the reporting disk. Here the positive area lies in the inner disk and belongs to the cap component itself. The constants below have not been evaluated numerically. Restore physical lengths by \(1/k\) and areas by \(1/k^2\). [Perforated-polygon count and circle crossing](311-chamber-traces.md) · [Positive cap path](310-opposite-caps.md) · [Exterior sign areas](314-exterior-phase-volume.md)

## Forcing mass into the inner disk

Put \(\rho=|U|\) and \(K=B_{2.30}\). The third Dirichlet eigenvalue of \(Q\setminus\overline K\) is strictly greater than one. There is consequently a finite \(\tau>0\) such that
\[
  \Lambda=\lambda_3(-\Delta_Q^D+\tau\mathbf1_K)>1 .
\]
For completeness the three penalized eigenvalues increase to the hard-hole eigenvalues. The zero-extended hard-hole trials bound them above. For \(\tau\to\infty\), orthonormal first-three penalized eigenfunctions have bounded \(H^1_0(Q)\) norm and squared mass in \(K\) tending to zero. Subsequence limits are orthonormal in \(L^2\), vanish on \(K\), and have zero trace on its smooth boundary, so belong to \(H^1_0(Q\setminus\overline K)\). Weak lower semicontinuity and min–max give the reverse inequality. Only the fixed polygon and disk enter this choice. [Certified perforated count](311-circle-cut.py)

There is a common ceiling \(M\) for \(\rho\) throughout the chamber. Outside \(B_{2.38}\) use the uniform exterior collar bound on the compact polygon. Inside that circle the subcritical positive Helmholtz Poisson operator majorizes each real projection by the lift of the nonnegative masked boundary modulus. The lift of one is \(J_0(|x|)/J_0(2.38)\). This also gives a ceiling from the individual measurement. [Disk Poisson comparison](318-peak-upper.md) · [Uniform exterior bounds](191-all-size-planar-list.md)

The cap path has a uniformly observed open patch where \(\rho\ge b>0\) and the \(L^2\) Gram of \((u,v,\rho)\) has smallest eigenvalue at least \(\gamma>0\). This follows from cap area, analytic exterior compactness, and the traveling wave, as in the cap-path proof. Retain this patch and both caps in the same component \(D\) when lowering its threshold to any sufficiently small \(\epsilon<b/2\). On \(D\) use the reciprocal amplitude cutoff \(\eta\) of that proof. It equals one on the retained patch, vanishes off \(D\), and takes values in \([0,1]\). Every combination \(w=\eta(c_1u+c_2v+c_3\rho)\) with \(\sum c_i^2=1\) satisfies
\[
 \|w\|_2^2\ge\gamma,\qquad
 \int_Q(|\nabla w|^2-w^2)\le \frac{2\int_C\rho}{1/\epsilon-1/b}
 \le 4\epsilon M|Q|,\qquad |w|^2\le2\mathbf1_D\rho^2 .
\]
The last pointwise factor follows from \(u^2+v^2=\rho^2\). Applying penalized min–max on this three-dimensional span gives
\[
  2\tau\int_{K\cap D}\rho^2
       \ \ge\ (\Lambda-1)\gamma-4\epsilon M|Q|.                       \tag{2}
\]
Choose \(\epsilon\) small enough to leave a fixed mass \(m_0=(\Lambda-1)\gamma/(4\tau)>0\). This lower bound continues to hold as \(\epsilon\) is decreased. Choose \(d>0\) so the outer strip of \(K\) of thickness \(d\) has area at most \(m_0/(4M^2)\), and \(h>0\) with \(h^2|K|\le m_0/4\). At least \(m_0/2\) of the squared mass lies inside \(B_{2.30-d}\cap D\) above \(h\), giving the first claim with \(m=m_0/(2M^2)\).

## A single positive component on every circle

Choose \(x,\alpha\) as above, set \(q=\Re(e^{-i\alpha}U)\), and further decrease \(\epsilon\) in advance to be strictly smaller than \(\sigma=hJ_0(2.38)/4\). All choices of \(h,d,m\) in (2) were independent of this decrease. Let \(F\) be the component of \(\{q>\epsilon\}\cap C\) containing \(x\). Then \(F\subset D\). Put \(Z=(q-\epsilon)\mathbf1_F\), extended by zero. In distributions
\[
                  (-\Delta-1)Z\le \epsilon\mathbf1_F .
\]
Indeed on \(F\) the left side equals \(\epsilon\), its trace on \(\partial F\) is zero, and zero extension contributes a nonpositive boundary distribution. This last sign also follows without boundary smoothness by testing the equation with \(\phi\min(1,Z/\delta)\) for nonnegative smooth \(\phi\) and discarding the nonnegative gradient-square term before taking \(\delta\downarrow0\). Positive-level truncation on the selected component gives the admissible Dirichlet tests.

Let \(P_s\) denote the empty-disk Helmholtz Poisson operator on \(B_s\). Positivity of its resolvent gives \(Z\le P_s[Z|_{\partial B_s}]+\epsilon(P_s1-1)\), since \((-\Delta-1)(P_s1-1)=1\) with zero trace. The native wall may cross this reporting disk: the comparison concerns the globally zero-extended \(Z\). Therefore at the selected point,
\[
              (P_s(Z|_{\partial B_s}))(x)\ge h-\epsilon/J_0(2.38).
\]
Let \(L\) bound the positive Poisson density with respect to arclength, for all \(|x|\le2.30-d,\ |y|=s,\ 2.30\le s\le2.38\). It is finite by the fixed interior clearance, smoothness of the disk kernel, and the strict spectral gap on this radius interval. Off the part of the circle counted in (1), \(Z\le\sigma\). On the part counted, \(Z\le M\). Hence
\[
  h-\epsilon/J_0(2.38)\le \sigma/J_0(2.38)+LM\,\mathcal H^1(F\cap\partial B_s\cap\{q>\sigma\}).
\]
This gives \(\ell=h/(2LM)\) uniformly. At radii outside the true disk the real-pressure arcs are observed. Observed pieces connected in the strict-sign exterior must be assigned consistently. On a hidden circle (1) determines a minimum total length and permits several arcs.

## A localized occupancy test from the measured Cauchy traces

There is also a test for a *specified* inner arc. Work in a strictly subcritical reporting disk \(B=B_b\) with its outer rim in known fluid, for instance \(b=2.38\). Fix a clock, sign, and proposed exterior assignment for the chamber. Let \(Y=\mathbf1_C(\Re(e^{-i\alpha}U))_+\), or use just a selected union of its positive sign domains. Its outer Dirichlet and outward derivative traces \(f,g\) are the corresponding masked values, with derivatives taken on the open assigned positive arcs. Choose a generic rim, or a rim with finitely many zero endpoints and no boundary source of positive measure there. For the physical assignment \(Y\) is continuous and nonnegative and \(\mu=(\Delta+1)Y\ge0\) by positive-part truncation. Let \(H=P_b[f]\), so \(0\le Y\le H\) in \(B\). [Sign-domain source and masked traces](315-source-moments.md)

Take any smooth inner test domain \(E\Subset B\) with connected surrounding layer \(A=B\setminus\overline E\). Let \(v\) solve Helmholtz in \(A\) with smooth nonnegative nonzero boundary drive \(\phi\) on the outer rim and zero on the inner rim. By subcriticality \(v>0\) in \(A\); \(w=-\partial_{\nu_A}v>0\) on \(\partial E\) by Hopf's lemma. Green's identity gives
\[
   \int_{\partial E} wY\,ds\ \ge\
   B_\phi:=\int_{\partial B}(f\,\partial_{\nu_A}v-\phi\,g)\,ds .        \tag{3}
\]
The difference is precisely \(\int_A v\,d\mu\). The identity follows by smooth cutoff at the outer rim, or weak integration by parts; a source carried by the inner rim has zero weight \(v\). Thus the right side uses only the proposed masked exterior Cauchy data and an empty-layer solve.

For any specified measurable arc \(S\subset\partial E\) and pressure threshold \(t\ge0\),
\[
 |\{Y>t\}\cap S|\ \ge\
 \frac{\bigl[B_\phi-\int_{\partial E\setminus S}wH\,ds-t\int_S w\,ds\bigr]_+}
      {\sup_S(wH)}                                                     \tag{4}
\]
when the denominator is positive, with length measured by arclength. Indeed \(Y\le H\) on the omitted part and \(Y\le t\) below threshold on the test arc. This supplies a lower bound on occupied length in a chosen portion wholly inside the native disk without prior continuation there. A positive numerator with vanishing denominator rejects the assignment. Parallel inner curves give area bounds by integrating positive lengths with the corresponding coarea weight. Different clocks or masks must all describe disjoint signs and compatible chamber assignments; for example the lower bounds for opposite signs cannot total more than the available length.

For a concentric probe there is a sharp scalar form using only the two rim means. Write \(A(r)\) for the circular mean of \(Y\), \(H_0(r)=J_0(r)\), and \(v(r)=A(r)/H_0(r)\). The radial distributional equation gives \((rH_0^2v')'\ge0\) for \(0<r<b\). Consequently
\[
 A(r)\ \ge\ H_0(r)\left[v(b)-bH_0(b)^2v'(b)\int_r^b \frac{dt}{tH_0(t)^2}\right]_+ . \tag{5}
\]
Both \(v(b)\) and its one-sided radial derivative follow from \(f,g\). Continuous radial means extend the inequality to every \(r>0\). Equality before the positive-part clipping holds in every source-free intervening annulus. In particular take a concentric inner circle of radius \(a<b\), a radial Helmholtz solution with value zero and positive outward radial derivative at \(a\), and extend by zero inside. It is positive on \(a<r\le b\) by the same radial equation for its ratio with \(H_0\). The expression in brackets vanishes at \(a\), is negative below, and gives the exact radial profile by (5). This sharpness example concerns the local scalar equation.

The sign threshold and the total hidden area are forced conditionally on a last chamber. The local test uses proposed assignments and may give zero for a particular target arc. These results do not establish an additional size-only uniqueness radius.
