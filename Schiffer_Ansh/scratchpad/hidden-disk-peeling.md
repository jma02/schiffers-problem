# What remains visible after subtracting a common disk

All obstacles in this note are finite planar arrays of closed pairwise positively separated sound-soft disks. The incident wave and frequency are prescribed. The starting result identifies the extreme centers, their radii, and every array whose centers are all extreme, in the comparison class of disk arrays. [Center-hull and zero-circle argument](two-circles-reflection.md)

## Experiment 1. Subtract the physical source and continue in a bent complex direction

If a common disk has an accessible open wall arc, the Cauchy data of the common exterior field determine its Cauchy data on its entire circle. The wall normal derivative is real analytic along the circle by local analytic Dirichlet regularity, and the trace is zero. Equivalently a sufficiently thin collar exists around that entire circle free of every other disk, and connectedness of the collar propagates equality around it. Its physical outgoing component is therefore known, by the single-layer representation using this normal derivative. Subtract all such selected common components from the measured scattered field to obtain the outgoing residual \(W\). Other disks are now illuminated by \(I+\sum_A w_A\), where \(I=e^{ikd\cdot x}\) and \(w_A\) are the known outgoing components. The incoming field is still dominated by its traveling plane at real infinity.

The least convex carrier of \(W\) contains the center of any remaining disk whose outward zero arc can be reached by the residual and the known components on the complement of that carrier. Here is a precise sufficient situation which applies, in particular, when only one true disk remains. Its radius is \(a\), center \(c\), and \(W\) continues off some compact convex subset of its open disk by reflection; hence its least convex carrier \(C\) is inside that disk. Suppose \(c\notin C\). A smooth source contour for \(W\) in that same disk can be chosen inside a strict open halfplane facing away from \(c\), enclosing \(C\). On the opposite real circular arc \(I+W+\sum_Aw_A=0\) agrees with the physical boundary trace by continuation from the physical exterior. A contour strictly inside the true disk can also be used whenever its chosen convex carrier is inside and avoids \(c\). A general several-disk residual requires this arc agreement to be checked, as its convex carrier can meet the true circle.

Use a complex coordinate centered at \(c\). On the complexified circle set \(z=a\lambda,\ \zeta=a/\lambda\). For the real source \(y\) the Hankel kernel depends on

\[
 D_y(\lambda)=(a\lambda-y)(a/\lambda-\bar y).
\]

Its two potential branch points are \(\lambda=y/a\) and \(a/\bar y\). The direct and inverted images of the source contour of \(W\) both lie in the same strict facing halfplane, because inversion preserves the sign of the projecting linear functional. Both are compact; enlarge their union to a closed halfplane still avoiding the opposite starting arc and the origin. Enclose the other, known disks by very slightly larger pairwise disjoint disks avoiding the candidate disk. In the \(\lambda\)-plane their direct images are exterior disjoint disks, and their inverted images are interior disjoint disks, with no overlaps between the two groups. These disks avoid zero.

The complement of a closed halfplane together with finitely many pairwise disjoint closed disks is connected. One can detour paths in the remaining open halfplane around each disk using its free circular arc; equivalently no union consisting of one convex central set and disjoint convex leaves that meet it in convex intersections can enclose a hole. Hence the zero identity continues from the starting arc to a ray tending to infinity, or to zero, in the opposite halfplane. The path may bend. Kernel logarithms and square roots continue continuously on it without meeting roots. On the fixed compact part of the path the branches range over compact sets uniformly in each source contour. At infinity on the selected ray, \(|D_y|\asymp|\lambda|\) for each of the finitely many contours, with bounded winding on the tail and a uniform factor depending on the contours' positive distance from zero. At zero use \(|D_y|\asymp|\lambda|^{-1}\). Hankel functions continued along any of the finitely bounded sheets and the necessary source derivatives then grow at most as \(\exp(C\sqrt{|\lambda|})\) or \(\exp(C/\sqrt{|\lambda|})\), respectively. This follows also directly from the entire Bessel series plus its logarithmic companion. Polynomial derivative factors do not affect the bound.

There is a direction in the open opposite semicircle transverse to \(d\). On its outward \(\lambda\) ray, or its reciprocal reflected ray with the other end chosen, the incident exponential grows as \(\exp(c|\lambda|)\) or \(\exp(c/|\lambda|)\). The two ends have opposite signs in the incident real exponent for the same angular direction. This contradicts the zero identity. In particular an individual outgoing component retains its own center in its convex carrier regardless of where the other disks lie.

**What worked.** Known disjoint sources outside a tested disk do not require one common physically visible ray. Paths in the one-complex-variable circle avoid their direct and inverted disks simultaneously. **What fails.** This lower containment does not put the least convex residual carrier inside the hull of the remaining centers. Secondary scatter from a removed physical disk can put continued singularities in its direction.

## Experiment 2. A genuine barrier to the bent-path argument

Take the candidate circle of radius one about zero. Let an alternative source array have disks centered at \((\pm1.1,0)\) of radius one and \((0,\pm4.2)\) of radius three. These four disks are pairwise disjoint and none contains the origin. The inversions of the first two are disks centered at \(\pm(1.1/0.21)\) on the horizontal axis, of radius \(1/0.21\). Each of these meets both vertical radius-three disks, because

\[
 \sqrt{(1.1/0.21)^2+4.2^2}<1/0.21+3 .
\]

The two inverted horizontal disks are mutually disjoint, and so are the vertical pair. Their fourfold alternating cycle separates zero from infinity: join consecutive centers by straight segments, each lying in the union of its two intersecting disks. The resulting rhombus surrounds the origin. The upper and lower unit-circle points lie on the inside of that rhombus. This shows why replacing all remaining source supports by their full physical disks may block a bent complex path even when the trial center is outside every one. It is a geometry counterexample to that deduction, not an example of equal physical columns.

## Experiment 3. Exact adjacent singular endpoints for collinear arrays

Suppose all true centers lie on a known line, identified with \(\mathbb R\). If there are at least two disks the datum determines that line from its center hull and forces all rival centers onto the same line. The reflected continuation construction confines each disk's continued unknown set to a closed subinterval of its own open diameter. Thus the common total field has a single-valued continuation off a compact subset of the line. Define its intrinsic singular set \(S\) by removing each real neighborhood on which the two physical off-line determinations glue as a regular Helmholtz solution. This is a compact closed subset of the diameter intervals. It is determined by the measured germ, since the two halfplanes connect through the distant exterior of those compact intervals.

Every true disk center belongs to \(S\). If \(c\notin S\), enclose the portions of \(S\) to its left and its right by two disjoint thin smooth rectangles strictly away from \(c\) and from a vertical sector based there. The outgoing Green representation on the two resulting contours along the complex zero-circle gives growth \(\exp(O(e^{|s|/2}))\), using the same direct/inversion images as in Experiment 1. Both contours and their inversions miss a pair of sufficiently narrow vertical sectors. The incident wave grows as \(\exp(c'e^{|s|})\) on a ray in one such sector with suitable choice of end and angular point. The zero circle is accessible around its upper and lower poles: the reflected continuation and the physical field coincide in the exterior collar portion and therefore give the same zero trace. This contradicts \(c\notin S\).

Let two adjacent disks have centers \(x_1<x_2\). Write \(r\) for the rightmost point of \(S\) in the first disk and \(l\) for its leftmost point in the second. Then

\[
 r=x_1+\frac{a_1^2}{l-x_1},\qquad
 l=x_2-\frac{a_2^2}{x_2-r}.
\]

To prove the first equation start at the positive diameter endpoint of the first circle and move radially outward. The first obstruction is precisely \(l\), since \(S\) is compact and the disk intervals are separated. Up to any earlier point the whole radial segment and a fixed angular neighborhood are regular. The exact radial Volterra reflection formula in the linked note continues the solution across the corresponding inward segment. It agrees with the already known upper and lower determinations on their overlapping connected local strips. Thus all inward axis points down to the inverse of \(l\), exclusive, are regular for the two-sided continuation. If that inverse point were regular as well, extend the inward segment a little further. The same Volterra operator is locally invertible on every finite log-radius interval (identity plus a smooth triangular kernel). Its inverse applied to this regular inward segment yields a smooth two-sided extension of the actual field through the alleged first outward obstruction \(l\). It remains a Helmholtz solution by agreement on the two open sides, hence analytic by elliptic regularity. This contradiction proves the equality. Reversing the rays and disk roles proves the other. The radii are strictly greater than zero and the physical gaps guarantee \(x_1<r<l<x_2\).

**What worked.** In real collinear geometry it is the first obstruction along a clear interval that must reflect. The Volterra inverse prevents complete cancellation at its inverse point. The statement does not assume that whole limiting continuation intervals consist of singularities. **What fails.** Farther obstructions can be hidden behind the first one, so the same proof does not reflect an arbitrary given interior singular point.

## Experiment 4. A disk between two known neighbors

Suppose the two known neighbors are the extreme disks and there is exactly one disk between them. The absence of any hidden disk can already be tested by subtracting the two physical outgoing components: no regular field equal to a plane wave plus a decaying correction at infinity can have a zero disk completely in its regular region, since the finitely many regular angular modes eligible at a zero circle all decay at infinity.

Find \(r_-\), the last singularity inside the left known disk, and \(l_+\), the first singularity inside the right known disk. Their inverses through the respective known circles give \(l_-\) and \(r_+\). The first pair lies in the gap structure between the left and middle disks, and the other pair in that between the middle and right disks. For the middle center \(x\) and radius \(a\) the equations are

\[
 a^2=(x-r_-)(x-l_-)=(r_+-x)(l_+-x).
\]

All four endpoints are determined without locating the unknown circle. The linear term in the difference is nonzero since \(r_-<l_-\le r_+<l_+\). In particular

\[
 x=\frac{r_+l_+-r_-l_-}{r_++l_+-r_--l_-},\qquad
 a=\sqrt{(x-r_-)(x-l_-)} .
\]

Thus every three-disk true array is identified against arrays with at most three disks at arbitrary frequency, including collinear disks with arbitrarily small positive gaps. For noncollinear centers the extreme-center theorem already applies without a comparison-count bound.

If an arbitrary-count rival to the collinear three-disk array has two or more hidden disks, its leftmost one is in the coaxal pencil \(b^2=(y-r_-)(y-l_-)\), \(y>l_-\). Within this pencil the diameter intervals strictly increase by inclusion as \(y\) increases: the derivative of \(b\) exceeds one. Thus either the leftmost candidate is strictly inside the true middle disk, coincides with it, or contains it. Containment or equality would put \(r_+\), an intrinsic singular point of the rightmost hidden rival disk, inside the leftmost one, impossible for distinct disjoint disks. The leftmost rival is strictly inside the true disk. The same argument from the right applies to the rightmost rival. All the disks between these extremes also lie strictly inside the true middle disk because their disjoint collinear diameter intervals lie between the contained ones. This reduces the remaining arbitrary-count alternative to replacing one disk by several strictly internal collinear disks. It does not yet exclude that alternative.

**What worked.** Two adjacent known circles supply independent equations for both unknown geometric parameters. **What fails.** One recovered neighbor alone supplies only a nested one-parameter pencil, and the endpoint equations by themselves permit multiple disks nested inside a single true hidden disk.
