# Quantitative exclusion of growing transverse wavenumbers

Take the setting of [the bounded-transverse-wavenumber argument](thin-normal-shells-beyond-the-first-band.md). The fixed inner wall is a smooth planar Jordan curve of length \(L\), possibly nonconvex and trapping. The outer wall is its outward normal graph of height \(H=h+h^3 W_h\), with \(W_h\) uniformly bounded in each smooth norm. Measure lengths in fixed units with \(L=1\) in the proof. There are constants \(c>0\) and \(h_0>0\) such that equality of the full complex far fields for any one traveling plane wave requires
\[
       kh>c\log(L/h) \qquad(0<h<h_0).
\]
For **exact parallel walls**, \(H=h\), there is a \(\delta>0\) such that equality requires
\[
       kh>(L/h)^\delta \qquad(0<h<h_0).
\]
The constants can depend on the inner wall and the width-family bounds. The proof does not optimize the exponent. It concerns an enclosing candidate with this specified geometry.

## Polynomial losses in the shell estimates

Set \(b=1+kh\). In the proof an error bounded by \(C b^N\) for some fixed constants is written \(O(b^N)\), with the exponent allowed to increase across different estimates. Only finitely many such increases occur. First restrict to \(b\le h^{-\delta_0}\) for a sufficiently small positive exponent, shrinking it as needed to satisfy finitely many inequalities. Consider a hypothetical sequence of matches; the bounded-band result allows restriction to \(b\to\infty\).

Use the notation of the linked proof and take \(M=\lceil 2b/\pi\rceil+1\). On the modes above \(M\), \(P_0-(kh)^2\) has uniformly bounded inverse from \(L^2\) to scaled \(H^2\), since the denominator is at least a fixed fraction of the unshifted symbol. The full elliptic estimate gives \(\|w\|_{H_h^2}\le Cb^2\). Each additional fixed scaled tangential derivative costs a fixed power of \(b\), by differentiating and using the same elliptic estimate. It follows that the high-mode tail, its first transverse derivative trace and its fixed scaled tangential derivatives are \(O(hb^N)\) in the norms used in the linked proof. The matrices \(T_L,Z\) and each fixed number of their derivatives have polynomial norm in \(b\): each entry is bounded, all distinct transverse eigenvalues have spacing bounded below, and \(M=O(b)\). The same first-order conjugation therefore gives, uniformly in \(m\le M\),
\[
 -(a v_m')'-p_m^2 v_m=F_m,\quad \|F_m\|_2\le C b^N,\quad
 p_m^2=k^2-(m\pi/h)^2,\quad a=1-h\kappa .
\]
Moreover \(\|v-u\|_{L^2(\ell^2)}\le Chb^N\), \(\sum_m\|v_m\|_2^2=1+O(hb^N)\), and the inner material conormal of the normalized state satisfies
\[
 g=h^{3/2}\partial_\nu U_{\rm norm}
    =\sqrt2\pi\sum_{m\le M}m v_m+O_{L^2}(h b^N),
 \qquad \|g\|_2\le C b^N .
\]
All operations in this reduction use a fixed number of derivatives, regardless of \(M\).

## The exposed-arc test with a shrinking angle to tangency

Let \(\sigma'=a^{-1/2}\). The oscillatory phases needed below are \(\psi_0=\pm(p_m/k)\sigma\) for real \(p_m\), and \(\psi_0=\eta s\) with \(\eta\) in a fixed small interval about zero. For the former, \(c_s=(1-|\psi_0'|^2)^{1/2}\ge c_*/b\), since \(1-p_m^2/k^2\ge\pi^2/(kh)^2\) and \(hb^2\ll1\). The constant slopes in \([-1,1]\) and incident directions are compact parameter sets. On any fixed strictly curved, strictly supporting arc, \(d\cdot\tau(s)\) is nonconstant for every unit \(d\). Consequently there is a finite collection of shorter test intervals and fixed normalized nonnegative bumps such that for each direction and constant slope one of these intervals has tangential separation bounded below by a common positive constant. The slopes \(\pm(p_m/k)\sigma'\) differ from constants by \(O(h)\), so the same selection works. For the zero slope one may select an interval on which all \(|\eta|\le\eta_0\) work simultaneously for a fixed \(\eta_0>0\).

For any of these separated tests the estimate, with fixed powers independent of the chosen mode, is
\[
       \left|\int g(s) f(s)e^{-ik\psi_0(s)}ds\right|
               \le C k^{-1} b^N .                                      \tag{1}
\]
Here are details of polynomial uniformity as the normal cosine tends to zero. Use the ray map \(X=\gamma(s)+tq(s)\) with \(q=\psi_0'\tau-c_s\nu\). Every fixed number of derivatives of \(q\) costs a fixed power of \(b\), by \(c_s\ge c_*/b\). Use physical distances \(t\asymp t_0=\epsilon b^{-A}\) with a fixed sufficiently large \(A\) (only first derivatives are needed to select \(A\)). Then \(X\) is inside the solid, its distance from the wall is at least \(c t/b\) by the signed distance expansion, and the ray Jacobian is comparable to \(c_s\). One may work directly in \((s,t)\) integrating the identity for the single layer pointwise at \(X(s,t)\), with the ray Jacobian as weight. This avoids needing global injectivity of a ray chart.

For a source point \(y\) on the wall put \(r=|X-y|\) and \(u=(X-y)/r\). Uniformly for all such points,
\[
             |y-\gamma(s)|\le C b |u-q|.                               \tag{2}
\]
In fact \(y-\gamma(s)=(t-r)q+r(q-u)\). For \(r\ge t\) the supporting half-plane gives \((r-t)c_s\le r|u-q|\). For \(r<t\) we are within \(2t\) of \(\gamma(s)\), where the normal displacement of a point of the wall is bounded by a constant times its chord length squared. Thus, writing \(l=t-r\), one has \(l c_s\le r|u-q|+C(l+r|u-q|)^2\); the term \(2Cl^2\) is absorbed since \(t\ll c_s\), proving (2).

Use the layer calculation and incident-wave identity in the linked proof. Its amplitude in ray coordinates takes the same form, with the compactly supported unit-integral \(t\)-bump now scaled by \(t_0\). Its fixed seminorms are polynomial in \(b\). All fixed derivatives of the distance and the Hankel amplitudes cost fixed powers of \(b\) by the lower bound on \(r\). For a source on the enlarged local arc with parameter \(s_0\) the stationary Hessian in \(s\) at \(s_0\) is \(c_s J_t/t\), bounded below by an inverse power of \(b\), where \(J_t\asymp c_s\) is the ray Jacobian. Use a cutoff at \(|s-s_0|\le \epsilon' b^{-A'}\) with fixed \(A'\) large enough that the Hessian retains its sign and half its lower bound by the polynomial third-derivative bound. In this neighborhood the one-dimensional quadratic change of variable for stationary phase and its inverse have polynomial fixed seminorms by the Hessian bound. Outside it the arclength-chord comparison and (2) give an inverse-power lower bound on \(|u-q|\); for sources outside the enlarged arc there is a fixed chord gap. Integration by parts in \(t\) costs fixed powers of \(b\), since the phase derivative there is \(q\cdot u-1=-|q-u|^2/2\). These estimates also justify termwise use of the fixed-order large-argument Hankel expansion since \(kr\gg1\) once \(\delta_0\) is small enough. The leading layer term is the prescribed boundary test times \(i/(2k)\), and the uniform remainder is \(O(k^{-2}b^N)\). The incident term is rapidly decreasing to any fixed order up to polynomial losses, using \(s\)-integration by parts and tangential separation. The interior representation gives its constant amplitude at most \(Ck^{-1/2}\|g\|_2\) by evaluation at a fixed interior point. This proves (1). The same uniformity applies to the linear-phase tests at all \(|\eta|\le\eta_0\).

## All channels away from a transverse threshold

For \(p_m^2>0\) take the positive square root. If \(p_m\gg1\), the Liouville transform from the bounded-band proof gives
\[
 v_m=a^{-1/4}(A_m^+e^{ip_m\sigma}+A_m^-e^{-ip_m\sigma})
          +O_{L^\infty}(b^N/p_m),\qquad |A_m^\pm|\le C(1+b^N/p_m).
\]
For \(p_m^2<0\) the elliptic energy estimate is \(\|v_m\|_2\le C b^N/|p_m^2|\). Distinct positive frequencies satisfy \(|p_m-p_n|\ge c/(hb)\) by subtracting their squares. Pairing any smooth fixed bump with a nonzero phase difference \(q\sigma\) costs \(O(1/|q|)\).

Choose a fixed large integer \(T\). If all \(|p_m^2|>b^{2T}\), the WKB and evanescence errors in the conormal sum are \(O(b^{N-T})\), including the polynomial number and weights of the modes. Apply (1) with each propagating sign. The singled-out coefficient has weight comparable to \(m\) because the bump has unit integral and \(a\to1\). Cross terms cost \(O(hb^N+b^{N-T})\), using the frequency separation and, for opposite signs, \(p_m>b^T\). Thus every coefficient times its weight is \(O(hb^N+b^{N-T})\). In this case all powers denoted by \(N\) can be chosen independently of \(T\): no amplitude is being differentiated at a rate depending on \(T\), and the bounds use only one inverse frequency at a time. Choose \(T\) large and then \(\delta_0\) small. Summation contradicts unit shell norm as \(b\to\infty\).

Otherwise there is exactly one exceptional index \(j\) with \(|p_j^2|\le b^{2T}\), since transverse squares are separated by at least \(c/h^2\) and we take \(hb^T\ll1\). Every other channel has \(|p_m^2|\ge c/h^2\). For the exceptional mode the scalar equation and a one-dimensional energy estimate give \(\|v_j\|_{H^1}\le C b^N\), with \(N\) now allowed to depend on the fixed \(T\). Pairing this mode with the test phase of any other propagating mode costs \(O(h b^N)\) by one integration by parts. All other WKB or evanescence errors and all cross-phase terms in these tests are also \(O(hb^N)\). Applying (1) gives \(m |A_m^\pm|\le C h b^N\) for every other propagating mode. Consequently
\[
  \|w-u_j e_j\|_2 + \|g-\sqrt2\pi j v_j\|_2 \le C h b^N,
  \qquad \|u_j-v_j\|_2\le C h b^N.                                   \tag{3}
\]
On one of the fixed exposed intervals selected for zero slope apply the linear tests (1) to a bump \(f\) equal to one on a smaller interval \(I\). The Fourier transform of \(fg\) on \(|\xi|\le\eta_0 k\) has \(L^2\) norm \(O(k^{-1/2}b^N)\) by (1). For \(fv_j\) the complementary frequencies have norm \(O(k^{-1} b^N)\) by its \(H^1\) bound. Plancherel and (3) yield
\[
                   \|u_j\|_{L^2(I)}\le C h^{1/2}b^N .                  \tag{4}
\]

## Propagating the remaining channel

Test the exact unscaled Dirichlet form with \(\phi(s)e_j(t)\). The transverse derivative term minus \(k^2\) is exactly diagonal, giving \(\Lambda_j(H^{-2}-h^{-2})-p_j^2\). In the tangential and curvature terms integrate all derivatives onto the test to estimate the contribution of \(w-u_j e_j\). Its homogeneous end traces remove boundary terms. The resulting test has norm at most \(C b^N\|\phi\|_{H^2}\), since each transverse derivative of \(e_j\) costs at most a power of \(b\). Thus
\[
       -(a_j u_j')'+(V_j-p_j^2)u_j=r,\qquad
       \|r\|_{H^{-2}}\le C h b^N .                                     \tag{5}
\]
Here \(a_j=\int A^{-2}e_j^2dt\) has a uniform positive lower bound and bounded \(C^2\) norm. The potential satisfies \(\|V_j\|_\infty\le C b^2\); when \(H=h\) it satisfies \(\|V_j\|_\infty\le C\). Indeed the diagonal tangential form is \(\int a_j|u_j'|^2+2d_j\operatorname{Re}(u_j'\bar u_j)+l_j|u_j|^2\), giving effective multiplication \(l_j-d_j'\). In the form in the linked proof the coefficient of \(e_j'\) inside the tangential square is \(O(h^2)\) and the multiplication coefficient is \(O(h)\), with the same bounds for fixed derivatives. These terms and the curvature term are uniformly bounded here. The contribution of size \(b^2\) is \(\Lambda_j(H^{-2}-h^{-2})\), which vanishes for exact parallels.

Remove the weak residual by solving \((-(a_j z')'+z)=r\) on the circle. Uniform ellipticity and the ordinary one-dimensional \(H^2\) estimate by duality give \(\|z\|_2\le C h b^N\). Now \(y=u_j-z\) satisfies (5) with right-hand side \(F=(1-V_j+p_j^2)z\), of \(L^2\) norm \(O(h b^N)\); in particular \(y\in H^2\). It has norm \(1-o(1)\) and \(\|y\|_{L^2(I)}\le Ch^{1/2}b^N\).

For completeness set \(B_0=1+b\) in the variable-width case and \(B_0=1\) for exact parallels. The Liouville transform for \(a_j\) reduces the equation to \(-Y''+(V-p_j^2)Y=G\) on an interval of bounded length, periodically identified, with \(\|V\|_\infty\le C B_0^2\) and \(\|G\|_2\le Chb^N\). The observation interval has length uniformly bounded below. If \(p_j^2<-2CB_0^2-1\), coercivity gives \(\|Y\|_2\le\|G\|_2\). Otherwise, set \(P=\max(1,B_0,\sqrt{\max(p_j^2,0)})\). A cutoff energy estimate on the observation interval bounds \(\|Y'\|_{L^2(I')}/P\) by \(C(\|Y\|_{L^2(I)}+\|G\|_2)\) on its middle half. Take an initial point in that half with this bound for \((Y,Y'/P)\) pointwise. For \(p_j^2\ge B_0^2\) the constant oscillator for this vector is skew-adjoint and the remaining matrix has norm at most \(CB_0^2/P\le CB_0\). In all remaining cases the whole matrix has norm \(O(B_0)\). Gronwall along the circle therefore gives
\[
       1-o(1)\le C e^{C B_0} h^{1/2} b^N .
\]
For variable width this is impossible if \(kh\le c\log(1/h)\) for sufficiently small \(c>0\). For exact parallels it is impossible if \(kh\le h^{-\delta}\) for sufficiently small fixed \(\delta>0\). This last choice of exponent also enforces every preceding small-power requirement.

## A necessary detuning in the polynomial window for variable widths

Take the same fixed sufficiently small positive exponent \(\delta\) as required for the polynomial error estimates, now for the full variable-width family. A hypothetical sequence of matches with \(kh\le (L/h)^\delta\) must have integers \(j=j_h\) and wall points \(s_h\) such that, in the same fixed length units,
\[
                  kH_h(s_h)=\pi j_h+o(h^2kh).                          \tag{6}
\]
In particular \(\operatorname{dist}(kh,\pi\mathbb N)\le C h^2kh\). This condition reaches beyond the logarithmic exclusion.

Indeed (3)–(5) still hold and give the Liouville equation with small global forcing and small observed mass. In its variable \(x\), its real potential is
\[
   V(x)=-2\Lambda_j W_h(s(x))+O(1+h^2b^2),\qquad
   \|V'\|_\infty\le Cb^2 .
\]
These follow directly from the diagonal form, including its differentiated coefficients and the uniformly smooth Liouville correction. Since \(|p_j^2|\le b^{2T}\) and \(hb^T\ll1\), we have \(\pi j\sim kh\sim b\). If \(p_j^2\le\inf V-\epsilon b^2\), coercivity contradicts the unit norm. If \(p_j^2\ge\sup V+\epsilon b^2\), set \(Q=p_j^2-V\) and \(P^2=b^2+\max(p_j^2,0)\). Then \(Q\asymp_\epsilon P^2\), \(|Q'|/Q\le C_\epsilon\). The energy \( (|Y'|^2+Q|Y|^2)^{1/2}/P\) propagates along the circle with bounded amplification by differentiation, since its forcing contribution is at most \(|G|/P\). The same cutoff estimate on the observed interval as above gives \(\|Y\|_2\le C_\epsilon(\|Y\|_{L^2(I)}+\|G\|_2)\), again a contradiction. Thus the distance of \(p_j^2\) from the range of \(-2\Lambda_j W_h\) is \(o(b^2)\). Continuity supplies \(s_h\) with \(p_j^2+2\Lambda_j W_h(s_h)=o(b^2)\). Expanding \(k^2H_h(s_h)^2-\Lambda_j\) gives (6).
