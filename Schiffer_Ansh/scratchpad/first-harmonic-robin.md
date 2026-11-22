# Variable Robin coefficients on circular components

Fix a planar incident traveling wave \(I=e^{ikd\cdot x}\) with \(k>0\). For a finite collection of closed disks with positive pairwise gaps, each wall may independently be soft or obey \(\partial_\nu U+h_i(\theta)U=0\) with
\[
 h_i(\theta)=h_{0i}+b_i e^{i\theta}+c_i e^{-i\theta},
 \qquad |b_i|,|c_i|\le k/2 .
\]
The angle uses the outward normal of the individual disk and a fixed physical coordinate system. The constant part can be arbitrarily large. Assume the measured direct field exists, and exclude a disk with identically matched impedance \(h_i(\theta)=-ik\,d\cdot\nu(\theta)\). Among these arrays the one far field determines the disks, all wall labels and every coefficient. Every real profile \(h_{0i}+v_i\cdot\nu\) with \(|v_i|\le k\) satisfies the hypotheses, including the equality case.

This extends the fixed-impedance [characteristic derivative proof](all-mixed-disk-arrays.md). We retain the two traces \(P=w_z(z,\zeta_*)\), \(Q=w_\zeta(z_*,\zeta)\), \(w=U-I\), the punctured inversion tiling, and the word coordinate \(w'=g^{-1}(q)\), \(T=|w'|\). Here \(d=d_x+i d_y\). The all-branch upper rate used to identify the disks is \(L=k/2\) in \(T\).

## Experiment 1. The extra term can be as large as the incident type

For a disk of center \(C\) and radius \(a\), write \(\zeta=J(z)=\bar C+a^2/(z-C)\). Its derivative wall equation is
\[
 U_z-J'(z)U_\zeta+\beta(z)U=0,\qquad
 \beta(z)=\frac{a h_0}{z-C}+b+\frac{c a^2}{(z-C)^2}.
\]
Indeed \(e^{i\theta}=(z-C)/a\) on the physical circle. In the reverse variable the roles of \(b,c\) interchange. The sole new term in the unknown Volterra kernel of the derivative proof is the additional part of \(\beta(z)R(z-s,J(z)-\zeta_*)\). On compact paths missing the marks this kernel is analytic and bounded, so the continuation and reverse finite-mark transfer are unchanged. The known opposite trace terms acquire at most polynomial factors at the marked ends.

At a center let \(w'=T e^{i\theta}\), \(z(T)=C+a^2/(T e^{-i\theta}-\bar C)\). For the additional term \(c a^2/(z-C)^2\) the product with the path differential at \(S\le T\) is bounded by
\[
 |c|\frac{|T e^{-i\theta}-\bar C|^2}{|S e^{-i\theta}-\bar C|^2}\;dS .
\]
The ratio tends uniformly to one when \(T-S\) stays bounded and \(T\to\infty\). On this same range \(R(z(T)-z(S),J(z(T))-\zeta_*)\to1\) uniformly, since the product of its two arguments is \(O((T-S)/S)\). Consequently, for \(E>0\), the limsup of the weighted kernel integral is at most \(|c|/E\). For detail split at \(S=T/2\). Below that midpoint the factor \(e^{-ET/2}\) beats all polynomial losses and the Bessel bound \(e^{C\sqrt T}\). Above it the ratio and \(R\) are uniformly bounded and \(e^{-E(T-S)}\) is integrable. Dominated convergence after substituting \(v=T-S\) proves the stated limit. The added constant \(b\) makes a vanishing contribution at this end. All old derivative terms have weighted norm \(o(1)\).

At an exterior infinity reached after crossings, take the late coupled anchor of the derivative proof with \(|J(z)-\zeta_*|\le\delta\) on the terminal ray. There \(\beta(z)\to b\), and for fixed \(E>0\) the additional weighted norm is bounded in limsup by
\[
 |b|\int_0^\infty e^{2\sqrt{p\delta v}-Ev}\,dv,\qquad p=k^2/4 .
\]
This tends to \(|b|/E\) as \(\delta\downarrow0\). The old returning-infinity kernel norms tend to zero under the same late anchor choice. For each \(E>L\), both endpoint norms are therefore strictly less than one, even when \(|b|=L\) or \(|c|=L\). The weighted running supremum yields the all-branch bound of type \(L\) by letting \(E\downarrow L\). No smallness bound on \(h_0\) enters.

**What worked.** The new zeroth-order term has a nonzero limiting operator norm at either end of the continuation. Its exact value in the exponential weight permits equality in the first-harmonic amplitude bound.

## Experiment 2. Identify the exceptional profile and recover the wall

On a canonical primary center branch reflecting a physical exterior ray, the incident forcing is \(I(z,J(z))\) times
\[
 B(z)=\frac{ik}{2}\big(\bar d-J'(z)d\big)+\beta(z).
\]
The rational function \(B\) vanishes identically exactly when \(h_0=0,\ b=-ik\bar d/2,\ c=-ikd/2\), equivalently \(h=-ik\,d\cdot\nu\). For every other profile, \(B\) has finite order at the center. Along the fixed maximizing incident ray the product has logarithm \(LT+O(\log T)\). The opposite scattered derivative then has \(O(e^{C\sqrt T})\) growth. A hypothetical strict loss of exponential type for the unknown derivative cannot cancel the forcing, since its Volterra integral gains at most polynomial factors times \(e^{C\sqrt T}\) in the unweighted estimate. This proves a sharp center branch just as for a constant impedance. At all other finite word marks the forward and reverse equations have bounded coefficients, preserving sharpness between an inverse pair. The positive singularities and the all-branch upper rate now identify all disks by the same squared-depth argument.

On each recovered disk any difference of two possible finite Fourier profiles is real-analytic in the angle. If it is nonzero somewhere it is nonzero on an open arc, where subtraction forces both the trace and normal derivative of the common field to vanish. Unique continuation contradicts the traveling incidence. A soft label versus a finite impedance produces the same contradiction. This proves coefficient and label recovery.

The excluded profile yields an actual counterexample when complex nonpassive coefficients are allowed. For an isolated disk with \(h=-ik\,d\cdot\nu\), the unscattered traveling wave satisfies the boundary condition exactly. It is the unique radiating total field. Indeed for any homogeneous outgoing field on this disk the exterior Dirichlet-to-Neumann operator, using the radially outward derivative, has Fourier eigenvalues \(kH_n^{(1)\prime}(ka)/H_n^{(1)}(ka)\). All these have strictly negative real part because \(J_n(x)^2+Y_n(x)^2\) has strictly negative derivative on \(x>0\). Nicholson's integral expresses this squared modulus as a positive-weight integral of \(K_0(2x\sinh t)\), whose derivative is strictly negative. On the other hand the homogeneous Robin condition for purely imaginary \(h\) gives \(\operatorname{Re}\int\bar w\partial_\nu w=0\). Thus all trace coefficients vanish and exterior Dirichlet uniqueness gives \(w=0\). Consequently every disk with this incident-matched profile really has the empty far field, at every radius and frequency. No real \(h\) is identically matched. [Nicholson's integral, NIST DLMF 10.9.30](https://dlmf.nist.gov/10.9.E30)

**What failed.** If arbitrary first-harmonic amplitudes are allowed, the two kernel norms in Experiment 1 need not be below one at \(E\downarrow k/2\). A proof using only the all-branch upper type would require a different estimate or further data about the profile.
