# Arbitrary planar arrays of disks with unknown individual soft, hard or constant Robin walls

The [path-induction proof for sound-soft disks](all-soft-disk-arrays-path-induction.md) extends to a finite array where each disk independently has a homogeneous Dirichlet, Neumann, or constant Robin condition. Given one traveling plane wave at any \(k>0\) and its full complex far field, such an array is identified among all arrays with unknown positions, radii, positive gaps, finite counts and these boundary labels. For Robin conditions write \(\partial_\nu U+\eta_i U=0\), with the outward radial normal of the disk, and assume the physical direct problem under consideration has a radiating solution. This includes the usual well-posed acoustic impedances and the Neumann choice \(\eta_i=0\). The constants on matching disks are determined. The following gives all changes to the scalar proof.

## 1. One characteristic differential identity for every label

Retain the tiles, isolated marks, exceptional set \(\Sigma\), characteristic variables, and \(J_i(z)=\bar c_i+a_i^2/(z-c_i)\) from the scalar proof. On the physical circle the radial derivative is
\[
  a_i\partial_\nu U=(z-c_i)U_z+(\zeta-\bar c_i)U_\zeta,\qquad
  \frac{\zeta-\bar c_i}{z-c_i}=-J_i'(z).
\]
Consequently \(U_z-J_i'U_\zeta+[a_i\eta_i/(z-c_i)]U=0\) on \(\zeta=J_i(z)\) for a hard or Robin wall. For a soft wall, differentiating its zero trace \(U(z,J_i(z))=0\) gives \(U_z+J_i'U_\zeta=0\). In either case the resulting identity holds holomorphically near the complexified physical arc:
\[
       U_z+\sigma_i J_i'(z)\,U_\zeta+\beta_i(z)U=0.
 \tag{1}
\]
Here \((\sigma_i,\beta_i)=(+1,0)\) for Dirichlet and \((-1,a_i\eta_i/(z-c_i))\) otherwise. The coefficient of the first characteristic derivative is one. In the reverse variable solve the same identity for \(U_\zeta\). In that variable \(z=J_i^{-1}(\zeta)=c_i+a_i^2/(\zeta-\bar c_i)\), the sign \(\sigma_i\) is unchanged, and the new zeroth-order coefficient is \(a_i\eta_i/(\zeta-\bar c_i)\) for Robin and zero for Dirichlet. This follows directly from the radial formulas or from \(\beta_i/(\sigma_i J'_i)\).

On the ordinary exterior, analytic continuation across a smooth physical circle is needed only in a thin collar to compare physical initial germs. It follows from analytic-boundary elliptic regularity for homogeneous Dirichlet or constant Robin data, or directly by analytic separation of variables in a small annulus about that one circle. In particular the scattered Green representation over sufficiently close inner contours used to start the scalar proof remains legitimate. Exact fixed radial transmutation for hard walls is also derived in [hard-ball-arrays.md](hard-ball-arrays.md).

## 2. The derivative Goursat equation and local transfer

At fixed opposite anchors put \(P(z)=w_z(z,\zeta_*),\ Q(\zeta)=w_\zeta(z_*,\zeta)\) for the outgoing scattered field \(w\). With the same \(R,\,Z,\,V\) as in the scalar proof,
\[
 w=w_*R(Z,V)+\int_{z_*}^z P(s)R(z-s,V)\,ds
               +\int_{\zeta_*}^{\zeta}Q(t)R(Z,\zeta-t)\,dt .
 \tag{2}
\]
Differentiating with respect to \(z\) gives the standalone \(P(z)\), and the same known-data integrals with kernel \(R_u\); differentiating in \(\zeta\) gives the standalone \(Q(\zeta)\) and kernels \(R_v\). Moving (1) to the scattered field and using (2) gives a scalar Volterra equation for \(P\) on every continued circular path:
\[
 P(z)+\int_{z_*}^z
 [R_u+\sigma_i J_i'(z)R_v+\beta_i(z)R](z-s,J_i(z)-\zeta_*)P(s)\,ds
   =\text{known terms depending on }Q,\ w_*,\ I.
 \tag{3}
\]
The known terms include \(-\sigma_i J_i'(z)Q(J_i(z))\), a finite integral of \(Q\) with the same three kernels in the other characteristic argument, and the incident factor
\[
 -I(z,J_i(z))
   [ik(\bar d+\sigma_i J_i'(z)d)/2+\beta_i(z)] .
 \tag{4}
\]
Changing the opposite anchor for \(P\) uses the \(z\)-derivative of (2), an identity with explicit standalone \(P(z)\) and kernels \(R_u\); the reverse anchor change has the same form. Just as before this preserves finite-end regularity and upper type along a terminal ray, including at infinity since the opposite-anchor path is fixed and all added kernels cost at most polynomial factors times \(e^{C\sqrt T}\). The analogous change for \(Q\) follows by exchanging variables. All continuations off \(\Sigma\), including those after a backtrack, follow by first-crossing induction with (3), since it is a regular local Volterra equation as long as \(z\ne c_i,\infty\).

## 3. Uniform bounds at all marks and genuinely sharp branches

The first-order type bound \(L=k/2\) for the derivative traces on **every sheet reached by a finite path** still holds in the large coordinate \(w'=g^{-1}(q)\). Physical exterior paths have outgoing derivative traces of square-root growth from the compact Green layers. At both finite noncentral paired endpoints all coefficients \(J_i'\), \(\beta_i\) and all kernels remain bounded, so the two-direction Gronwall transfer is identical.

At a primary center write \(w'=T e^{i\theta}\), \(z(T)=S_i(w')\), so \(|J_i'|\le CT^2,\ |\beta_i|\le CT\), \(|dz(S)/dS|\le C/S^2\), and \(|z(T)-z(S)|\le C(T-S)/(TS)\). The additional unknown kernels in (3), including the differential \(dS\), are controlled by
\[
 C\left[\frac{T(T-S)}{S^3}+\frac{T}{S^2}\right]
          \exp(C\sqrt{(T-S)/S}).
\]
After multiplying by \(e^{E(S-T)}\), \(E>L\), their integrals over \([T_0,T]\) are \(o(1)\) for the very same split \(S\le T/2\) or \(S\ge T/2\). Every known term has an extra factor bounded polynomially in \(T\) at worst. The first-order upper remains unchanged.

At a backtracked exterior infinity \(|J_i'|\le C/T^2,\ |\beta_i|\le C/T\). Use a sufficiently late coupled opposite anchor, so \(|J_i(z(T))-\zeta_1|\le\delta\le C/T_0\). The added unknown kernels are bounded in \(dS\) by
\[
 C\big((T-S)/T^2+1/T\big)e^{C\sqrt{\delta(T-S)}} ,
\]
for \(T_0\le S\le T\). The weighted integral is at most \(C/T_0\) times an integrable \(e^{C\sqrt{\delta u}-Eu}\) norm. Taking \(T_0\) large absorbs it with the previous \(C\delta\) term. The anchor change is fixed for each ray and gives the original derivative trace after (2). Thus the all-branch estimate survives every word and every permitted label.

To obtain an actual sharp branch at a primary center, use a reflected exterior ray on which the incident modulus equals \(\exp((k/2)T+O(1))\). There \(J_i'\) has magnitude comparable to \(T^2\), while \(\beta_i=O(T)\); since \(d\ne0\), the bracket in (4) has magnitude comparable to \(T^2\) for all sufficiently large \(T\). So a hypothetical smaller derivative type fails to balance it, even with all polynomial factors in (3). The opposite true derivative trace on this physical exterior ray has square-root growth. At each finite inverse word the exact reverse equation (1) has the same regular local Volterra bounds, so genuine positive type at every isolated mark follows exactly as in the scalar proof.

## 4. Recover radii, centers and labels

Two data-matching arrays give the same initial pair of derivative germs by exterior Rellich uniqueness. The common exceptional set follows from genuine reachable singularities and the small-disk detour argument. The all-branch bound \((k/2)\lambda(g)\) and its sharp realization at each original center give the squared-depth comparison and hence mutual containment and equality of the entire disk collections. These estimates never assume a candidate label is known.

On a now common physical circle, opposite Dirichlet and Robin labels force both the value and normal derivative of the same field to vanish. If both are Robin but their constants differ, subtraction first forces the value to vanish everywhere on that circle, then its normal derivative vanishes too. Either case contradicts unique continuation and nonzero traveling incidence. Thus each individual boundary label and constant is determined.

**What worked.** The two homogeneous physical labels impose opposite signs between the same two characteristic derivatives on their circle. The derivative of inversion grows quadratically at its central mark and decays quadratically at infinity; the Volterra kernel \(R_v\) supplies exactly the required extra distance factor at the center. A constant Robin term has one lower polynomial order there.

**Scope.** This is a comparison among disk arrays. A general smooth unknown wall does not supply the required family of circle inversions. The underlying well-posed physical direct problem or existence of the measured radiating total field is assumed when arbitrary complex constant Robin parameters are included.
