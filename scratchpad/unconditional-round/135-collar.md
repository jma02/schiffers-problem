# Continuing one relative pressure phase through the full collar

Fix one planar sound-soft experiment at any \(k>0\) with prescribed incident wave \(p=e^{ikx}\). Here \(x=d\cdot X\) and \(y=d^\perp\cdot X\) are oriented orthonormal coordinates. The measured far field fixes the total \(U\) on the far exterior. Choose any fixed unit \(\alpha\) and write
\[
                  A+iB=\alpha\overline p\,U .
\]
Thus \(A\) is a real quadrature measured relative to the incident phase at the *same spatial point*. It can be formed from the known complex exterior germ. All the statements below allow arbitrary shell index and independent real pressure phases. None presupposes an entire real phase.

## Two real periods determine the full continuation

On a connected open region where the far determination of \(A\) has a single-valued real analytic continuation, form
\[
 P=\frac{\Delta A}{2k},\qquad Q=-2k A_x-P_x,\qquad
 \omega=P_y\,dx+Q\,dy,\qquad
 \eta=(P-yP_y)\,dx-yQ\,dy .                                           \tag{1}
\]
The region must include an open patch with the correct original determination, or be reached by a specified continuation path. The full complex field continues locally everywhere \(A\) does. Around a closed path \(\gamma\), the return changes \(B\), as a germ, by exactly
\[
                   \oint_\gamma\eta+y\oint_\gamma\omega .              \tag{2}
\]
In particular the prescribed full determination is single-valued precisely when both periods vanish on every homology generator. If it already exists on an outer annulus, one hole deeper in a larger annulus introduces no new test when the same outer loop generates its homology.

Indeed demodulating Helmholtz gives \(\Delta A=2k B_x\) and \(\Delta B=-2k A_x\). Consequently \(B_x=P,\ B_{yy}=Q\). The identity \(\Delta^2 A+4k^2 A_{xx}=0\) continues with \(A\). It gives \(Q_x=P_{yy}\), so both forms in (1) are closed. In the original field \(\omega=dB_y\) and \(\eta=d(B-yB_y)\). Along any continuation path integrate them with their original constants to obtain \(H,C\), respectively, and take \(B=C+yH\). Then \(B_x=P,\ B_y=H,\ B_{yy}=Q\) give back the complex Helmholtz equation. This proves (2). Even a nonzero return vanishing at the base point may change its derivative, so both periods matter. Locally the only lost functions are \(i\bar\alpha p(a+by)\) with real constants \(a,b\). Calibration fixes them on the initiating patch.

## A failure of single-valued continuation before the scalar endpoint forces earlier material

Let \(W\) be a verified smooth Jordan solid, \(d_W=\operatorname{dist}(\,\cdot\,,E_W)\), and \(D_t=\{d_W<t\}\). Let \(T>0\) be the supremum depth of a single-valued full continuation on \(D_t\), and \(T_A\) its analogue for \(A\). They are finite: an entire \(A\) would lift on the simply connected plane to an entire calibrated total, whose outgoing difference from \(p\) must vanish. This contradicts its zero trace on \(\partial W\). For each \(0<t<T_A\) the full continuation to \(D_t\) exists exactly when all the periods (1) there vanish. The sets \(D_t\) are connected by nearest-wall segments. On a simply connected real test ball an isolated zero of \(A\) creates no exception to the lifting formula.

**If \(T<T_A\), every smooth strictly buried matching solid \(K\Subset W\) has clearance \(\delta_K<T\).** Here \(\delta_K=\min_K d_W\), and \(K\) may be disconnected. Thus if all potential owning zero sheets at depths \(0<r<T\) have been discarded, a nonzero period farther inside the scalar continuation excludes the last rival. This strict conclusion also covers the case when the inner parallels pinch and there is no isolated point of blowup. [Earlier first-sheet test](../counting-buried-candidates-from-the-first-wall-sheet.md) · [One-sided tests at a singular terminal](../curvature-at-the-first-inward-contact-of-a-single-wave.md)

The physical exterior of \(K\) supplies the full continuation on \(D_{\delta_K}\), so \(\delta_K\le T\). Suppose equality and choose \(s\) with \(T<s<T_A\). Every \(z\in K\cap\{d_W=T\}\) lies on \(\partial K\), by moving toward a nearest exterior point. In a small graph box about \(z\) the native exterior of \(K\) is connected and meets \(D_T\) on an open set along such a segment. Its scalar \(A_K\) agrees with the scalar continued on \(D_s\) throughout that side by analyticity. Formula (1) in a small full ball gives a complex extension of \(U_K\) across \(z\), by choosing its two constants on that side.

These extensions glue through a neighborhood of the compact set of closest points. To see this explicitly, cover it by finitely many smaller graph patches with the full local extensions. On a sufficiently narrow normal tube of the corresponding relatively open portion of \(\partial K\), determine the added value at a point by continuation along the normal segment through its unique wall footpoint. Whenever two charts supply that segment, their germs agree on the exterior part, hence agree along the segment. Smaller patches and a finite cover give a genuine open extension together with \(E_K\). It contains all of \(\{d_W\le T\}\). Its complement in the compact \(W\), if nonempty, therefore has minimum depth strictly greater than \(T\). This would extend the full collar past \(T\).

## Which spatial singularities must one material component join?

Suppose the scalar \(A\) has a single-valued continuation on the plane minus a known finite set of nonremovable points \(z_1,\dots,z_m\). Let \(v_j=(\oint\eta,\oint\omega)\) on a small counterclockwise circle about \(z_j\). For **every** admissible smooth candidate \(K\) for this column all the points belong to \(K\), and on each material component \(K_\ell\)
\[
                    \sum_{z_j\in K_\ell}v_j=0.                         \tag{3}
\]
The full unbounded native exterior with the finite set removed is connected. The measured scalar and the native scalar thus agree there. A mark in open fluid would be removable. A simple exterior parallel of the Jordan wall of \(K_\ell\) encloses precisely its own marks and no other material component. Both forms are exact near the loop with their physical primitives \(B_y,B-yB_y\), proving (3) by additivity. The large outer loop likewise gives \(\sum_j v_j=0\).

For a nonzero \(v_i\), any component containing \(z_i\) has diameter at least
\[
 \min_{\substack{J\ni i\\ \sum_{j\in J}v_j=0}}
                      \operatorname{diam}\{z_j:j\in J\}>0 .
\]
If the full set of marks is the only nonempty zero-sum subset, one material component contains them all. If a prior clearance removes all paths in the allowed core between two sets of marks whose sums do not vanish separately, the rival is impossible. More precisely, each connected component of the allowed core must itself contain marks of total period zero. The alternative of many tiny disconnected material pieces cannot evade (3). This statement is conditional on the measured scalar continuation, and allows marks on a material wall. Zero periods alone give no component assignment.

There is a separate way to put an individual mark strictly **inside** every candidate without a blowup estimate. Suppose a nonzero ordinary real phase \(\Re(cU)\) of one lifted germ on a sector near \(z_i\) has a full-ball regular continuation across the mark. Continuing that phase around \(z_i\) returns the same germ. By (2) its increment is \(\Re(ci\bar\alpha e^{ikx})(a+by)\), which cannot vanish on an open set unless \(a=b=0\). Thus \(v_i=0\). Any other lifted germ differs locally by an entire affine multiple of \(\bar\alpha i p\), so the same regularity holds for the physical branch at any hypothetical candidate wall through \(z_i\). That phase is nontrivial by the prescribed traveling incidence. Its zero set contains the \(C^2\) wall germ. In the plane the distinct tangents of the analytic nodal branches give a single analytic wall branch through the mark. Analytic Dirichlet boundary regularity now extends the full native field there. Its relative scalar agrees with \(A\) throughout the punctured ball by continuation, making the mark removable, a contradiction. Different marks can use different ordinary phases and none needs to be entire. [Planar nodal branches and analytic wall continuation](128-wall-clearance.md)

## A test at a first joint zero on a scalar nodal arc

Let \((x(s),y(s))\) be an analytic regular arc of \(A=0\) in a continued region, with \(y\) nonconstant. The condition that *some* local lift of this scalar measurement vanish along the entire arc is exactly
\[
 P(x'y''-x''y')-
 y'\!\left(P_x (x')^2+2P_y x'y'+Q(y')^2\right)=0
                         \quad\text{along the arc}.                    \tag{4}
\]
For any lift the left side is \(B'y''-B''y'\) along the arc. Where \(y'\ne0\) it vanishes exactly when \(B'/y'\) is constant. By real analyticity, \(B=a+by\) then holds on the connected arc, including its turning points. Subtracting that affine ambiguity gives the claimed lift. For the calibrated lift, a joint pressure zero with \(y'\ne0\) and \(B'=0\) there suffices, together with (4), to force the full arc of native zeros. Two joint zeros at different transverse coordinates also suffice. All derivatives in (4) come from the scalar continuation and the chosen arc. This provides a check on an entire proposed first-contact germ without evaluating the missing phase throughout it.

One joint zero alone does not fix the integration constants even among local fields with independent phases. For example
\[
 U_0=\sin(kx)+i\sin(kx/\sqrt2)\cos(ky/\sqrt2),\qquad
 U_1=U_0+i e^{ikx} y .
\]
Both solve Helmholtz, share \(A=\Re(\bar p U)\), and vanish at the origin. On the line \(x=0\), the first vanishes identically and the second only at the origin. This is a local control; the complete physical collar fixes the missing constants.

## An outgoing control realizing both period coordinates

Prescribe any nonzero real pair \((a,b)\) and let \(h=i p(a+by)\), an entire Helmholtz solution. On a finite straight slit between different endpoints take outgoing double and single layers carrying the jumps \(h,\partial_n h\) from the negative to the positive bank. For example, with the usual jumps for the outgoing fundamental solution of \(-\Delta-k^2\), the combined potential is \(D[h]-S[\partial_n h]\). Add the original unit incident plane. Near the interior of the slit, subtracting \(h\) on the positive bank matches both Cauchy data, giving a regular full-ball Helmholtz determination by weak gluing. Since \(\Re(\bar p h)=0\), the scalar for \(\alpha=1\) is single-valued analytic off just the two tips. Going once around either tip changes a lifted total by \(h\) or \(-h\), with opposite signs at the two tips. Thus (2) gives period vectors \(\pm(a,b)\). In particular both scalar tips are nonremovable.

The scattered far field is nonzero. Otherwise the layer vanishes on the connected slit complement by Rellich. Its two jumps would then vanish; the nonzero entire \(h\) cannot have both Cauchy data zero on the slit. This realizes the full affine ambiguity for a prescribed traveling plane and a compact radiating source. The source imposes prescribed jumps and has no sound-soft requirement. It does not realize a pair of matching solids. An arbitrary deep rival may still be consistent with the regular branches and all zero-period tests above.
