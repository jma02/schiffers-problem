# No asymptotic path with one finite free characteristic

Fix any bounded planar sound-soft obstacle \(K\) with \(C^2\) boundary and connected exterior \(E\), any \(k>0\) and one prescribed traveling wave. Write \(E^*=\{\bar z:z\in E\}\), \(\delta=d_1+id_2\). Use independent characteristics \(z=x+iy,\ w=x-iy\). Continue the physical total and its complex conjugate together along the same path in \(E\times E^*\). Denote their continued germs by \(U,\widetilde U\).

**Theorem.** No continuous path of joint zeros reached this way can satisfy
\[
                 |z|\longrightarrow\infty,\qquad w\longrightarrow w_*\in E^*.
\]
The interchanged assertion also holds. No meromorphic parametrization, finite covering degree, fixed logarithmic sheet, or rate of convergence of \(w\) is assumed.

In particular suppose a real analytic arc of a proposed wall lies in the physical exterior and has a nonempty fluid-side collar on which the candidate field agrees with the physical field. Its complexified Dirichlet identity supplies both zeros, since both real quadratures vanish there. Every continuation of that arc within the product of the two physical exteriors is subject to the theorem. This strengthens the [finite-pole obstruction](finite-pole-traveling-wave-escape.md) to escaping paths which need not supply an inverse sheet at infinity.

## Growth and the area bound

Write
\[
 U=e^{i k(\bar\delta z+\delta w)/2}+W,\qquad
 \widetilde U=e^{-i k(\bar\delta z+\delta w)/2}+\widetilde W.
\]
Take a disk about \(w_*\) compactly contained in \(E^*\), and restrict to \(|z|\) larger than a fixed disk enclosing every source. On this product the exterior layer representations give
\[
 W=W_0+P\log z,\qquad \widetilde W=\widetilde W_0+Q\log z .
\]
The coefficients are single-valued. All four have modulus at most \(\exp(C\sqrt{|z|})\) uniformly on the disk, enlarging the starting radius if needed. Indeed each outgoing or incoming order-zero Hankel kernel has a convergent regular series plus the logarithm of \((z-y)(w-\bar y)\) times a regular series. Here \(y\) is on the compact source boundary. Split off \(\log z\), use \(\log(1-y/z)\) and the locally chosen branches of \(\log(w-\bar y)\), and sum the absolute series bounded by a polynomial times \(\exp(C\sqrt{|z|})\). The initial finite access path gives a uniformly bounded choice of the remaining logarithms. This uses the physical single layer with integrable conormal. The two logarithmic coefficients extend to entire functions of \(z\) by the regular Bessel series. The [period formula](schwarz-period-exclusion.md) identifies them with nonzero multiples of the measured Herglotz wave and its reflected conjugate, respectively. They cannot vanish identically since a nonempty sound-soft obstacle has a nonzero far column and the Fourier transform of a finite measure is injective.

We will use a divisor area estimate. Suppose \(A(\xi,w)\) is nonzero and holomorphic on the log cover of the exterior of a disk times the \(w\)-disk. Assume its dependence on \(\log\xi\) is polynomial of bounded degree with single-valued holomorphic coefficients, and
\[
             \log^+|A(\xi,w)|\le C|\xi|
\]
on every fixed bounded angular interval, with constants depending on the interval. On each fixed compact subannular sector in \(\xi/R\), and each smaller \(w\)-disk, the zero divisor counted with multiplicity satisfies
\[
          \int |dw|^2+R^{-2}\int |d\xi|^2=O(R).                 \tag{1}
\]
Here \(|du|^2\) means the pulled-back planar area form \((i/2)du\wedge d\bar u\).

For the proof, a nonzero highest coefficient at some fixed \(w_0\) has a nonzero Laurent coefficient \(a_j\). On \(|\xi|=R\) its maximum modulus is at least \(|a_j|R^j\). A fixed finite difference through successive log sheets extracts that coefficient of the log polynomial. Consequently \(\log|A|\ge -C(1+\log R)\) somewhere on this circle within a fixed finite range of arguments. On a connected enlarged annular sector of the log cover in the scaled variable, the subharmonic functions \(R^{-1}\log|A(Ru,w)|\) are locally uniformly bounded above. Their local \(L^1\) norms are uniformly bounded, by subharmonic compactness and the preceding lower bound on one fixed compact set. Indeed otherwise a sequence violating the bound could neither converge locally uniformly to minus infinity nor admit a locally \(L^1\)-convergent subsequence. Apply Poincaré–Lelong with a smooth cutoff and the Euclidean area form in \((u,w)\), integrating the derivatives onto the cutoff. This proves (1). See [Dinh–Sibony on subharmonic compactness](https://people.math.harvard.edu/~demarco/Math274/DinhSibony_Introduction.pdf#page=28) and the [earlier divisor area argument](../scratchpad/soft-disk-angular-fibers.md).

## A path cannot wind infinitely often

Suppose such a path existed. Its tail has \(w\) in a strictly smaller disk and \(|z|\) arbitrarily large. In that tail only the lifted argument of \(z\) can change the logarithmic sheet. On any fixed finite angular sector the two simultaneous zeros on sheet \(m\) imply
\[
          k|\Im(\bar\delta z)|/2
               \le C\sqrt{|z|}+\log(1+|m|)+C.                 \tag{2}
\]
This follows by taking the larger of the two incident moduli. A continuous path in the joint zeros with a nonconstant escape lies on their one-dimensional analytic part. Any isolated point off that part is open and closed in the joint locus, so cannot occur on the path.

If the lifted argument is unbounded in either direction, for every sufficiently large \(M\) there are at least \(M\) distinct sheet indices with \(M\le |m|\le 2M\) at which the path meets the ray \(\bar\delta z=-i|z|\). At these crossings (2) gives \(|z|\le C'\log M\), while the minimum crossing radius tends to infinity by the assumed escape. Work over one small fixed sector centered on the ray. The joint curves of every sheet project into the **same single-valued divisor**
\[
                    G=U Q-\widetilde U P=0 .
\]
Indeed a change of sheet adds \(2\pi i m(P,Q)\). The log terms cancel, and \(\log^+|G|\le C|z|\). To see \(G\not\equiv0\), suppose otherwise. In a fixed open cone about the ray the first incident term dominates its scattered correction, and \(\widetilde U\) is bounded by \(\exp(C\sqrt{|z|})\) on the base sheet. Thus \(|Q|\le\exp(-c|z|)\) there. For any fixed \(w\) at which \(Q(\cdot,w)\) is nontrivial, this contradicts the circular log mean of an entire function. That mean is bounded below for large radii, while the negative contribution of the cone dominates the \(O(\sqrt{|z|})\) upper bound elsewhere.

For each sheet take the one-dimensional joint-zero part in a small fixed-radius Euclidean ball about its crossing, in the \((z,w)\) coordinates. These balls lie inside the sector and disk, uniformly for large \(M\). The joint curves have area bounded below by a fixed positive constant by area monotonicity for complex analytic curves through the ball center. No positive-area piece is counted twice. Any shared analytic arc from two different sheets would have \(P=Q=0\) on it, hence be a base-sheet joint zero, impossible anywhere in these balls by (2). Sum (1) for \(G\) over dyadic radii up to \(C'\log M+O(1)\). The total unscaled area is \(O((\log M)^3)\), contradicting the lower bound of order \(M\).

## A bounded sheet cannot carry an asymptotic path

The lifted argument is now bounded. By (2) the tail lies in one of two narrowing cones. Choose \(\sigma\in\{1,-1\}\) so that
\[
          t=\sqrt{\sigma\bar\delta z},\qquad
          \Re t\longrightarrow+\infty,\qquad |\Im t|\le B
\]
with the square root of positive real part. On a fixed sector about the positive real \(t\)-axis the path has a single sheet. Moreover **the entire common curve locus** in this sector and the smaller \(w\)-disk satisfies the same strip bound for large \(|t|\), with \(B\) enlarged once. This follows from (2) and \(|\Im(t^2)|=2|\Re t\Im t|\).

The common curves lie in the divisor
\[
                   H(t,w)=W(\sigma\delta t^2,w)
                               \widetilde W(\sigma\delta t^2,w)-1=0.
\]
The incident factors cancel exactly. This gives \(\log^+|H|\le C|t|\), in contrast to the quadratic bound on an individual total. The logarithmic coefficient of degree two is \(4PQ\), so \(H\) is nontrivial. Applying (1) to \(H\) on successively smaller fixed sectors of \(t/R\) and smaller concentric disks gives the estimates on the reduced common curves
\[
              \int |dw|^2=O(R),\qquad \int |dt|^2=O(R^3).
\]
On their normalization \(\Im t\) is a bounded harmonic function. With a smooth cutoff \(\chi(t/R,w)\) compactly supported in the larger product and equal to one in the smaller one, integration by parts against \(\chi^2\Im t\) gives
\[
 \int\chi^2 |dt|^2
     \le C B^2\int\big(R^{-2}|dt|^2+|dw|^2\big)
     =O(R).                                                   \tag{3}
\]
The identity of the energy form of \(\Im t\) with the area form of \(t\) follows from holomorphy. Normalizing the curve allows integration across its singularities, and compactly supported cutoffs pull back to compact support. This step controls the area in the original coordinates.

Take disjoint boxes centered at real \(T\in[R,2R]\), of fixed dimensions \(|\Re(t-T)|<2,\ |\Im t|<B+2\), times a fixed smaller disk about \(w_*\). There are order \(R\) such boxes. By (3) and the bound for \(dw\), one box in each large dyadic annulus has uniformly bounded common-curve area. Translate these boxes by \(-T\) in \(t\). By [Bishop's analytic compactness theorem, Theorem 5.1](https://link.springer.com/content/pdf/10.1007/s40590-026-00856-7.pdf), a subsequence has a locally Hausdorff limit which is analytic in the fixed open box. Here one first takes local Hausdorff convergence by compactness of closed sets on compact exhaustions. The limit is nonempty since the continuous path crosses each real coordinate in \([-1,1]\) in the translated box, with \(w\) uniformly tending to \(w_*\) at these crossings.

The limit therefore meets the horizontal complex line \(w=w_*\) in points with every real coordinate in \([-1,1]\) and imaginary coordinates in \([-B,B]\). The intersection has an interior accumulation point on that line. The identity theorem forces the whole line inside the box to belong to the limit. This contradicts the strip bound \(|\Im t|\le B\), and proves the theorem.

## Remaining obligation

The escape hypothesis concerns an actual path on the common complexified zero locus. A path with both characteristics becoming large, one characteristic reaching a source wall, or neither coordinate converging is a different question. In particular the real wall itself is compact and supplies no escape. This argument alone does not remove the last two-candidate enclosure.
