# Localizing the angular pattern at finite marks and closing the scalar wall test

Fix one attainable complex far field \(F\) of the prescribed planar wave \(p=e^{ikx}\), with \(y\) the oriented transverse coordinate. Assume \(A=\Re(\alpha\bar p U)\), \(|\alpha|=1\), continues single-valuedly and analytically on the plane minus finitely many nonremovable marks \(z_1,\ldots,z_m\). No finiteness of pole order or growth bound at the marks is required. In the notation of [135](135-collar.md), let \(v_j=(\oint\eta,\oint\omega)\in\mathbb R^2\) about mark \(j\), and define
\[
 h_\lambda=i\bar\alpha p(\lambda_0+\lambda_1 y),\qquad
 \Lambda=\sum_j\mathbb Z v_j .
\]
A continued total changes by \(h_{v_j}\) around a positive loop about \(z_j\). The \(v_j\) sum to zero; every physical component contains a subset of marks with sum zero. The marks and vectors are properties of the one column.

## Distinct balanced subsets give distinct full angular patterns

There is a canonical injective complex-linear map
\[
 {\cal M}:\ \left\{t\in\mathbb C^m:\sum_j t_jv_j=0\right\}
                     \longrightarrow C^\omega(S^1;\mathbb C).
                                                                    \tag{1}
\]
For every whole material component \(D\) of any matching array, its own outgoing conormal layer has far pattern \({\cal M}({\bf1}_{J})\), where \(J=\{j:z_j\in D\}\). Thus the partial pattern specifies the mark subset exactly and is the same for every component owning that subset, including components with different geometry in different candidate arrays. A component is individually silent exactly when it contains no mark. The image dimension in (1) is \(m-\operatorname{rank}_{\mathbb R}(v_1,\dots,v_m)\). The span of the actually realized component patterns has dimension exactly the complex rank of their subset indicator vectors. It may be smaller than the image dimension. The [general Green period theorem](../green-periods-and-all-material-components-of-a-single-wave.md) proves independence for disjoint radiating components and gives a chamber selection for globally single-valued fields. Here subsets can overlap and the full field can have infinitely many distinct continuations.

For a direct formula put \(v_\theta(X)=e^{-ik\theta\cdot X}\). Write \(G(u,v)\) for the closed Helmholtz Green form whose integral on a positively oriented Jordan curve is \(\int(v\partial_n u-u\partial_n v)\,d\ell\), with outward normal. Let \(h_0=h_{(1,0)},h_1=h_{(0,1)}\). Since these two fields and \(v_\theta\) are entire, there are global primitives \(d\psi_l=G(h_l,v_\theta)\). On any lifted sheet write \(B=\Im(\alpha\bar p U)\), \(c_0=B-yB_y,\ c_1=B_y\). The form
\[
   H_\theta=G(U,v_\theta)-d(c_0\psi_0+c_1\psi_1)                         \tag{2}
\]
is closed and single-valued on the punctured plane: the changes of its two terms under every return are identical. If \(\gamma_k\) is the outgoing fundamental solution's far-field constant for \(-\Delta-k^2\), take
\[
 {\cal M}(t)(\theta)=-\gamma_k\sum_jt_j\oint_{z_j}H_\theta .
\]
The small positive circles can be taken at any regular radius separating the marks. Additive constants in the primitives disappear for balanced \(t\). The definition also ignores an entire affine change \(h_\lambda\) of the initial total. On a native exterior parallel enclosing one complete material component the two \(c_l\) return to their original values. Hence the subtracted exact term integrates to zero. Green's formula there gives precisely the physical partial radiation, even if some enclosed marks lie on the material wall. The same identity on an arbitrary mark-free loop enclosing a balanced subset gives the Green integral of a single-valued lift there.

To prove injectivity, choose an additional base point \(z_0\) and smooth compact paths from \(z_0\) to the separate \(z_j\), avoiding the other marks, disjoint in their interiors, and straight near their ends. On path \(j\) place the outgoing double and single layers carrying the jumps \(h_{v_j},\partial_n h_{v_j}\). Use its orientation that gives return \(h_{v_j}\) at \(z_j\). Denote the resulting outgoing germ by \(L_j\); take \(L_j=0\) if \(v_j=0\). It continues along every path off the two endpoints, since subtracting the corresponding entire jump glues both Cauchy data. Around \(z_0\) its return is \(-h_{v_j}\). The slit construction and its nonzero monodromy are detailed in [135](135-collar.md).

The sum \(L=\sum_j L_j\) is regular on a lifted full neighborhood of \(z_0\). Its return there is zero and it is bounded in the punctured neighborhood on each of the finitely many banks after adding the required entire functions. For the bound, a single layer of a bounded density has an integrable logarithm there. The singular double-layer kernel along a straight terminal segment is a constant times the normal distance divided by squared distance to the source, with uniformly bounded absolute integral on each bank; the Helmholtz remainder is locally integrable uniformly. A bounded punctured-disk Helmholtz solution has a removable isolated point, for example by the local Fourier–Bessel expansion. It follows that \(u=U-p-L\) is single-valued off the original marks and outgoing near infinity. Split it as \(\sum_j u_j\) with \(u_j\) outgoing and single-valued off \(z_j\) alone. Specifically, use its two Cauchy data on a small circle around \(z_j\) in the exterior Green representation. Shrinking any circle leaves its exterior field unchanged by Green's identity in the intervening annulus, producing the isolated-site continuation without a distributional extension at the site.

Write \(W_j=u_j+L_j\) and \(M_j=W_j^\infty\). On any balanced weighted combination one has \({\cal M}(t)=\sum_jt_jM_j\). To see this, form (2) for each \(W_j\) separately, taking its real functions \(c_l^j\) from that field before applying any complex weights, and denote the resulting forms by \(H^j_\theta\). At \(z_i\), all terms for \(j\ne i\) extend on a full ball, as does the incident-plane contribution. Hence \(\oint_{z_i}\sum_j t_j H^j_\theta=t_i\oint_{z_i}H_\theta\). Near the auxiliary point \(z_0\) the balanced sum \(W_t=\sum_jt_jW_j\) has zero return, is bounded by the bank estimates above, and is therefore regular. The weighted functions \(\sum_jt_j c_l^j\) also have zero return there by balance. Their primitive correction thus integrates to zero around \(z_0\), as does \(G(W_t,v_\theta)\). On a large circle each \(W_j\) has its ordinary outgoing branch and the correction again integrates to zero. Adding the finite small-circle periods yields \(\sum_jt_jM_j={\cal M}(t)\), as claimed.

In particular the \(M_j\) are independent, even before restriction to balanced coefficients. If \(\sum t_j M_j=0\), the outgoing combination vanishes near infinity by Rellich. Its continuation around \(z_j\) changes by \(t_jh_{v_j}\), forcing \(t_j=0\) at every nonzero charge. For the remaining sites \(L_j=0\). Then \(u_j\) genuinely fails to extend at \(z_j\), since all other fields are locally regular there and \(A\) has a nonremovable mark there. Only one term in the remaining combination can be singular at that site, so its coefficient also vanishes. This proves (1). Changing the auxiliary base point can change the individual \(M_j\) assigned to unbalanced singletons; the balanced map (2) is independent of this choice.

## A closed curve needs at most one more physical pressure zero

First, suppose a joint zero arc of a reached sheet lies on an analytic scalar nodal branch whose ordinary spatial continuation is a mark-free Jordan curve \(\Gamma\). The continued full trace stays zero along the parametrized circle by the analytic identity theorem. After one turn its return difference \(h_{\sum_{z_j\ {\rm inside}\ \Gamma}v_j}\) vanishes on the initial arc. Since the transverse coordinate is nonconstant on any open arc of an analytic Jordan curve, this forces the enclosed set of marks to be balanced. Thus an unbalanced subset cannot even be surrounded by such a closed spatial continuation of a germ, regardless of whether one has identified the calibrated exterior.

Let \(\Gamma\) be a smooth analytic Jordan curve containing all marks strictly on its bounded side. The native exterior lift exists throughout its exterior because its generator has period \(\sum_j v_j=0\); the determination at infinity fixes it. Suppose \(A=0\) on \(\Gamma\) and its scalar arc identity (4) of [135](135-collar.md) holds there. Its calibrated exterior total then has trace \(h_\lambda\) on the entire curve for one pair \(\lambda=(a,b)\in\mathbb R^2\). This uses the analyticity of the trace and the fact that \(y\) is nonconstant on a Jordan curve. Subtracting \(h_\lambda\) gives an exterior solution with zero Dirichlet trace, incident wave \(p-h_\lambda\), and the *same* outgoing field.

For any far pattern \(G\), define the real row vector
\[
  \ell(G)=\left(
     \Im\frac{i\alpha G(d)}{\gamma_k},\
    -\Im\frac{\alpha\,\partial_\varphi G(d)}{k\gamma_k}
          \right),                                                     \tag{3}
\]
with \(\varphi\) increasing from \(d\) toward \(d^\perp\). Then
\[
                         \ell(F)\lambda=0 .                            \tag{4}
\]
Indeed for an outgoing field \(w\) with pattern \(G\), its pairings
\(\Im\int(\bar h_l\partial_n w-w\partial_n\bar h_l)\) on a large circle equal (3) by the same Green formula: \(\bar h_0=-i\alpha\bar p\) and \(\bar h_1=(\alpha/k)\,\partial_\varphi \overline{p_\varphi}|_{\varphi=0}\). Every entire incident field has zero integrated current through that circle. Subtract the flux identity for the actual physical incident plane from the identity for the zero wall illuminated by \(p-h_\lambda\); both scattered fluxes are \(k\|F\|_2^2\). This gives (4) at the specified single frequency.

Consequently **one actual joint zero on \(\Gamma\) at transverse coordinate \(y_0\) proves the whole curve is a matching wall whenever \(\ell_1(F)-y_0\ell_0(F)\ne0\)**. Here components are indexed \(0,1\). The zero gives \(a+by_0=0\), independently of (4). No tangential measurement at that zero is required. If \(\ell_0\ne0\), the only exceptional line is \(y=\ell_1/\ell_0\), common to every tested loop. On a false loop its joint zeros are exactly its intersection with that line. If \(\ell_0=0\ne\ell_1\), one joint zero anywhere suffices. For \(\alpha=i\), when this is the scalar admitting the finite-mark continuation, \(h_0=p\) and \(\ell_0(F)=-k\|F\|_2^2\ne0\). One cannot freely change \(\alpha\) while retaining the finite-mark hypothesis.

There is also a calibration test without a specified pressure reading: if a *reached* continued sheet vanishes along \(\Gamma\), then the calibrated \(\lambda\) belongs to \(\Lambda\). Under \(\ker\ell(F)\cap\Lambda=\{0\}\), that curve necessarily is a physical matching obstacle. A formal affine adjustment of an arbitrary local lift need not be reached. These tests decide proposed curves and allow two different calibrated curves to pass.

## Selecting walls from different candidate arrays

Take pairwise disjoint filled Jordan components \(D_i\), whose mark subsets \(J_i\) partition the marks and are each balanced. Either take mark-free analytic boundaries passing the scalar arc test with every mark strictly in its designated component, or take whole components already known to belong to possibly different physical arrays, allowing marks on their walls. Write \(F_i={\cal M}({\bf1}_{J_i})\). The exterior of their union has a single-valued calibrated lift \(U_*\): the loops around its components generate its first homology and all their periods vanish. In the first case its trace on \(\partial D_i\) is \(h_{\lambda_i}\) for real pairs \(\lambda_i\). In the second case \(\lambda_i\in\Lambda\): on the connected outer collar of each wall, the calibrated field differs from the borrowed owner's native zero-wall field by one reached shift. That collar and its physical trace are regular even when the wall contains marks.

The shifts of all these walls obey one necessary equation
\[
                    \sum_i\ell(F_i)\lambda_i=0 .                       \tag{5}
\]
On an exterior parallel enclosing \(D_i\) alone, the Green pairing of \(U_*\) against \(v_\theta\) gives \(-F_i/\gamma_k\) by (2), since that loop is balanced. It may be moved to the actual boundary, by the stated collar regularity. On a boundary with trace \(h_{\lambda_i}\), its integrated outward current equals \(\Im\int(\overline{h_{\lambda_i}}\partial_nU_*-U_*\partial_n\overline{h_{\lambda_i}})\): the subtracted term integrates to zero in imaginary part because \(h_{\lambda_i}\) is entire and equals the trace there. This is \(\ell(F_i)\lambda_i\) by (3). Summing the currents gives the flux of the calibrated exterior at infinity, zero for the original physical column. This proves (5).

In particular, for a partition into nonempty blocks, suppose the homomorphism
\[
       \Lambda^{\,q}\longrightarrow\mathbb R,\qquad
       (\lambda_i)_{i=1}^q\longmapsto\sum_{i=1}^q\ell(F_i)\lambda_i
                                                                    \tag{6}
\]
has zero kernel. This is rational independence of finitely many real numbers after choosing a \(\mathbb Z\)-basis of the charge group. It is a data condition; no genericity assertion is needed. **Every geometrically admissible selection of borrowed components for that partition is itself a matching array.** Indeed (5) forces all shifts to vanish, giving zero trace on the new array. Its continuation has prescribed incidence and outgoing field, so exterior uniqueness proves the claim. The same conclusion holds for tested mark-free loops each known to vanish on a reached sheet. Empty blocks correspond to optional silent components and give a zero row in (6); exclude them when applying this sufficient condition.

For example, suppose two reduced candidates realize the same partition and their two alternatives at each block are disjoint from every alternative at every other block. If \(s\) blocks offer genuinely different component shapes, (6) yields at least \(2^s\) distinct matches. A two-element list cannot have \(s\ge2\) under these tests. There is no such forced multiplication when two connected candidates both enclose all the marks. Their partial patterns are both the full \(F\); the flux test also allows both wall shifts to be zero. Thus neither finitely many marks nor their independent angular contributions alone rule out a nested last pair at one prescribed wave.
