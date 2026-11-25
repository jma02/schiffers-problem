# When two continued waves force four true pocket eigenvalues

The [one-sided Hardy comparison](planar-mismatch-pocket-spectrum.md) transfers two numerically close eigenvalues to the union of mismatched pockets of a discrepancy. An \(H^{-1}\) estimate additionally transfers the *individual physical phase spaces*. It tests whether two independent determinations on opposite sides can both be close to the same isolated doublet. The assumptions on connected planar solids, exact one-wave data, deletion of all matched common components and simple connectivity of each remaining discrepancy are as in the [topology audit](planar-pocket-hull-switch.md).

## 1. Quantitative spectral concentration of a continued mode

Let \(C\) be a bounded simply connected discrepancy on one side; let \(P_C=C\cap E_{\rm other}\) be its union of mismatched joint-fluid pockets. Put \(d=\operatorname{dist}(\,\cdot\,,\partial C)\), \(h=\sup_{C\setminus P_C}d\), and \(t=kh<1/4\). For a real Dirichlet eigenfunction \(u\) at \(k^2\), normalized in \(L^2(C)\), use
\[
          w=\zeta u,\qquad \zeta=(1-\sqrt{h/d})_+ .
\]
This belongs to \(H^1_0(P_C)\), and \(\|u-w\|_{L^2(C)}\le 2\sqrt{t}\). For \(h=0\) use \(w=u\). For \(\varphi\in H^1_0(P_C)\) extended by zero into \(C\), the weak Helmholtz equation gives
\[
 Q_{P_C}(w,\varphi)=\int_C
      (u\nabla\zeta\cdot\nabla\varphi-\varphi\nabla\zeta\cdot\nabla u).
\]
The boundary-layer bound on \(|u|^2/d^2\) in the cited comparison gives \(\int u^2|\nabla\zeta|^2\le16\sqrt{t}\,k^2\). To estimate the second term, the planar gradient-layer estimate gives \(\int_{d<s}|\nabla u|^2\le114\sqrt{s}\,k^{5/2}\), for normalized \(u\). Hence by integrating \(s^{-2}\) from \(h\) to infinity,
\[
 \int_{d>h}|\nabla u|^2/d\le228h^{-1/2}k^{5/2}.
\]
Since \(\|\varphi/d\|_2\le4\|\nabla\varphi\|_2\) and \(|\nabla\zeta|\le\sqrt h/(2d^{3/2})\) on its support, we obtain
\[
 \|(-\Delta^D_{P_C}-k^2)w\|_{\dot H^{-1}(P_C)}
              \le (4+2\sqrt{228})\, k\,t^{1/4}.                             \tag{1}
\]
The dual norm uses \(\|\nabla\varphi\|_2\). The identity holds by usual weak tests for each fixed \(h>0\), where \(\zeta\) is Lipschitz and \(\zeta\varphi\in H^1_0(C)\). [Davies, Theorems 4, 8 and Corollary 10](https://arxiv.org/pdf/math/9809171)

For \(0<\sigma<1\), let \(\Pi\) be the Dirichlet spectral projection onto the interval \(I_\sigma=[(1-\sigma)k^2,(1+\sigma)k^2]\). On the complement,
\[
  \sup_{\lambda\notin I_\sigma}\frac{\sqrt\lambda}{|\lambda-k^2|}
              \le\frac{\sqrt{1+\sigma}}{\sigma k}.
\]
Applying the Dirichlet eigenbasis identity for (1) and adding the cutoff error proves
\[
  \|(1-\Pi)(u|_{P_C})\|_2
     \le e(t,\sigma)
     :=2\sqrt{t}+(4+2\sqrt{228})t^{1/4}\sqrt{1+\sigma}/\sigma.                \tag{2}
\]
This holds for *every* normalized vector in the physical real phase two-plane. Let \(P\) be the union of all mismatched pockets. As \(P_C\) is a union of complete components, extending \(u|_{P_C}\) and \(w\) by zero on the other components gives (2) for the same spectral projection on \(P\). These assigned functions are regular Helmholtz solutions on each component of \(P\), some identically zero.

## 2. A test that uses both physical germs

Choose any two discrepancies \(C_i\) from opposite configurations. Select a real orthonormal basis of the physical phase two-plane in each \(L^2(C_i)\). Denote their four pocket restrictions, extended as above, by \(v_1,\ldots,v_4\). Let \(t_i=kh_i<1/4\), \(e_*=\max_i e(t_i,\sigma)\). If the spectral window of \(P\) has dimension at most three, there exists a unit vector \(a\in\mathbb R^4\) with \(\Pi\sum a_jv_j=0\), hence
\[
                   \left\|\sum a_jv_j\right\|_{L^2(P)}\le 2e_* .             \tag{3}
\]
Thus if the four-column \(L^2(P)\) Gram matrix has smallest eigenvalue \(>4e_*^2\), then **there are at least four actual Dirichlet eigenvalues of the mismatched pockets in \(I_\sigma\)**. More precisely the right side in (3) can be replaced by \(\sqrt{e(t_1,\sigma)^2+e(t_2,\sigma)^2}\), since (2) holds for the entire two-plane of each side. If using bases orthonormal on the measured pocket restrictions instead of the full discrepancies, replace each \(e(t_i,\sigma)\) by \(e(t_i,\sigma)/(1-2\sqrt{t_i})\), since \(\|u|_{P_{C_i}}\|_2\ge(1-2\sqrt{t_i})\|u\|_{L^2(C_i)}\).

Only finitely many interior evaluations are needed to give a sufficient rank witness once these basis normalizations are fixed. Choose disjoint measured disks \(B_{r_m}(x_m)\subset P\) and
\[
 b_m^2=2\pi\int_0^{r_m}J_0(ks)^2s\,ds.
\]
Every Helmholtz combination \(v=\sum a_jv_j\) on the disk has circular mean \(v(x_m)J_0(ks)\); therefore \(\sum b_m^2|v(x_m)|^2\le\|v\|_{L^2(P)}^2\). If the matrix \((b_mv_j(x_m))_{m,j}\) has smallest singular value exceeding the applicable bound in (3), four near-\(k^2\) eigenvalues are forced. The four restrictions here may have nonzero intersecting phase span; the test is operative specifically when the two continuations are sufficiently independent with measured amplitude. At an exact lower-mode gap, if \(P=P_{C_i}\), \(N_{C_i}^<(k^2)=1\), and \(\lambda_1(P)<(1-\sigma)k^2\), domain monotonicity ensures every one of the four near-\(k^2\) modes in this conclusion is at or above \(k^2\).

Conversely, if there are exactly two modes in the window and \(e(t_i,\sigma)/(1-2\sqrt{t_i})<1\), each physical two-plane projects isomorphically onto that same window, with the sine of its largest principal angle bounded by this number after \(L^2(P)\) normalization. As \(t_i\to0\) at fixed \(\sigma\), the two restrictions become close to each other as planes in \(L^2(P)\). Matched linear combinations then also converge to each other in every \(C^m\) norm on a fixed compactly contained known disk, by interior estimates for their homogeneous Helmholtz difference. This is stronger than the existence of two approximate eigenvalues on each side. In particular, two physically observed wave planes that remain separated in such interior tests cannot explain their mismatch with a lone trapped doublet, irrespective of near-resonant amplification of the individual fields.

**Worked.** Two different physical determinations give four weak residual estimates against the same pocket operator. Measuring their mutual linear independence can therefore double the spectral charge at the tested scale. **Limit.** Independence for each fixed pair does not give a uniform angle between the two phase spaces in a degenerating family. Near-coinciding two-planes can use the same near-resonant doublet. The [exposed-switch obstruction](planar-pocket-hull-switch.md) uses single-plane radiation to reject many such configurations by a different route.
