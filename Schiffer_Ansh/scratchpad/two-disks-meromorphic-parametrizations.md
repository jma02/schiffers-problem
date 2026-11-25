# Two disks also identify rivals with meromorphically parametrized wall patches

This supplies the omitted-two-values case of [the entire-parameter theorem](disk-array-entire-parametrized-rivals.md). Take two true disks, both soft, and an admissible \(C^2\) soft rival with a patch on each wall component given by meromorphic Cartesian functions of the full complex parameter plane, real on an interval. At any frequency and incidence the rival equals the true array. Together with the preceding theorem this holds for every number of true disks. The componentwise soft, hard or constant-Robin version applies if the rival components are connected real-analytic curves and each has one such meromorphic patch. This note concerns the complete physical obstacle; its intermediate local classification also permits logarithmic spirals.

## 1. Directional coefficients on the rectangular log lattice

Rotate the center line to be real and denote the now possibly oblique unit direction by complex \(d\). Let \(T(z)=(z-\alpha)/(z-\beta)\), where \(\alpha,\beta\) are the two real finite limit points, and \(\gamma=\beta-\alpha\ne0\). Write \(Z=x+iy,W=x-iy\) for the two meromorphic coordinate functions, so \(W(t)=\overline{Z(\bar t)}\). If either attains either limit point, the existing two-disk local argument applies, reversing the two coordinates if needed. Assume both omit both points. Then \(T(Z),T(W)\) are nowhere-zero entire functions, including where \(Z\) or \(W\) has a pole since \(T(\infty)=1\). Write \(T(Z)=e^A,\ T(W)=e^B\), where \(A,B\) are nonconstant entire. We may choose \(B(t)=\overline{A(\bar t)}\), hence their Nevanlinna characteristics agree at every radius.

The word marks in the changed coordinate are \(Q^{\mathbb Z}\cup bQ^{\mathbb Z}\) for \(Q>1,\ b>0\). In the logarithmic coordinate the marks become a lattice and one translate. At a physical finite mark \(p\), use \(s=\log(T(z)/T(p))\) in its neighborhood. For the \(z\)-characteristic trace \(P\) the positive directional indicator is that of \(\exp(C/s)\), with
\[
            C\in\{ik\gamma\bar d/2,\ -ik\gamma d/2\}.
\]
For the \(\zeta\)-characteristic trace \(Q_*\) near a finite mark of its coordinate the two possibilities are
\[
            D\in\{ik\gamma d/2,\ -ik\gamma\bar d/2\}.
\]
Here a positive directional indicator means that along every ordinary directional ray the limsup of the logarithm times the radial distance equals the positive part of the indicated real linear form; logarithms are truncated below at zero. Indeed an even inversion word acts in the \(T\)-coordinate by \(u\mapsto cu\), and an odd word by \(u\mapsto c/\bar u\) for some \(c>0\). Near \(w=\infty\), \(\log T(w)=\gamma/w+O(w^{-2})\). Thus at the final physical mark \(s=\log T(w)\) for even words and \(s=-\overline{\log T(w)}\) for odd words. The two directional formulas now follow from [the oriented derivative trace estimates](disk-mark-interior-of-arbitrary-rival.md), by substitution. The same assertions hold on reciprocal rays with bounded translation and \(O(1/T)\) remainder in \(w\) having an analytic expansion at \(1/T=0\). In the primary estimates such a change preserves the incident slope, the line element bounds and all kernel estimates; continuation through finite inverse pairs preserves them as well.

Take any of the infinitely many distinct numbers \(a_j=j\log Q\), \(j=1,2,\ldots\), and any parameter \(t_0\) with \(A(t_0)=a_j\). Then \(Z(t_0)\) is a finite isolated mark since \(Q^j\ne1\). Suppose \(A'(t_0)B'(t_0)\ne0\). If \(W(t_0)\) is finite, the regular local mark comparison makes it a finite isolated mark too. The forward and reverse bounded-kernel equations identify the directional indicators along \(t=t_0+r e^{i\theta}\), \(r\downarrow0\), for both continued traces. Consequently
\[
             C/A'(t_0)=D/B'(t_0).
             \tag{1}
\]
In fact the positive parts of \(\Re(C e^{-i\theta}/A')\) and \(\Re(D e^{-i\theta}/B')\) agree for all \(\theta\), determining the complex numbers uniquely. The noncompact parameter surface access here is that of Experiment 1 of the linked entire-parameter note.

If \(W(t_0)=\infty\), then \(B(t_0)\in2\pi i\mathbb Z\), and \(W(t)=\gamma/[B'(t_0)(t-t_0)]+O(1)\) is a simple pole. The identical conclusion (1) holds with \(D=ik\gamma d/2\), the incident slope at that infinity. To verify it, use the actual chart \(W=f(Z)\), with \(f\) a simple pole at the finite mark. Parameterize a fixed radial approach by \(v=1/|t-t_0|\). Its source terminal coordinate has derivative \(O(v^{-2})\), while its paired target is \(v\) times a nonzero constant plus \(O(1)\). The opposite scattered trace has zero first-order type on every sheet at infinity; its bounded histories in the circle-form Goursat equation cost only polynomial factors times \(\exp(C_0\sqrt v)\). Thus the known terms other than the explicit incident forcing have zero first-order type. The unknown kernel has the very same terminal estimates as at a primary circle. In detail \(|f'|=O(v^2)\), a constant-Robin coefficient \(\eta\sqrt{f'}/(\pm i)=O(v)\), and \(|Z(v)-Z(u)|\le C(v-u)/(uv)\) for \(v\ge u\ge v_0\). The absolute source kernel in the derivative equation times its line element is bounded by
\[
 C\,[v/u^2+v(v-u)/u^3]\exp(C\sqrt{(v-u)/u})\,du .
\]
For every positive weight \(E\), multiplication by \(e^{E(u-v)}\) makes its integral \(o(1)\). The explicit incident derivative has leading nonzero multiplier of order \(v^2\), by the \(f'\partial_\zeta I\) term. For a soft wall one can use its tangent derivative or the scalar equation. The same upper bound and growing-ray lower contradiction as at a true primary mark hence give the positive part of \(\Re(ik\gamma d\, e^{-i\theta}/(2B'(t_0)))\). This proves (1) at every such simple target pole. The logarithmic lattice and its two omitted limit points exhaust all other endpoint possibilities.

## 2. Counting the preimages forces an affine relation

Let \(\mathcal C\) be the finite set of possible quotients \(D/C\) from the preceding formulas. The entire function
\[
       H=A' B'\prod_{c\in\mathcal C}(B'-cA')
\]
vanishes wherever \(A=a_j\), for all \(j\). At critical points of either entire function the explicit factors suffice. The growth of \(H\) in Nevanlinna characteristic satisfies \(T(r,H)\le C_1 T(r,A)+o(T(r,A))\) off a set of finite linear measure if \(A\) is transcendental. Indeed \(T(r,A')\le T(r,A)+m(r,A'/A)\), \(B\) has the same characteristic, and the logarithmic derivative lemma yields \(m(r,A'/A)=O(\log^+ T(r,A)+\log r)=o(T(r,A))\) at the indicated radii. Finite sums and products give \(C_1\) depending only on \(|\mathcal C|\). The statement for \(B\) uses the same argument. [Logarithmic derivative lemma and characteristic, original course text](https://www.math.purdue.edu/~eremenko/dvi/GOmainfile.pdf)

If \(H\not\equiv0\), apply the truncated second main theorem to \(A\) and \(q\) of the values \(a_j\). Their preimages are disjoint and all are zeros of \(H\), so
\[
   (q-2)T(r,A)\le\sum_{j=1}^q\overline N(r,A=a_j)+o(T(r,A))
     \le T(r,H)+o(T(r,A)).
\]
The first fundamental theorem bounds the counting function on the right by the characteristic. Choosing a fixed \(q>C_1+2\) and taking arbitrarily large radii outside the exceptional sets is impossible. If \(A\) is a polynomial, \(B\) has the same degree and \(H\) is a polynomial, so its infinitely many distinct zeros already imply \(H\equiv0\). In all cases nonconstancy and the finite product show \(B=cA+b_0\) for a fixed \(c\in\mathcal C\), \(b_0\in\mathbb C\). [Second main theorem with truncated counting functions](https://people.math.harvard.edu/~siu/math213a/second_main_theorem_of_nevanlinna.pdf)

## 3. The physical spiral cannot close

For real parameter values, \(\bar A(t)=cA(t)+b_0\). The solutions form an affine straight line because a nonconstant real arc exists. The exponential of that line is either a ray, a circle, or a logarithmic spiral with both nonzero radial and angular speeds. In the first two cases the physical arc after \(T^{-1}\) is part of a generalized circle; the [tile-edge sign and propagation argument](disk-array-one-algebraic-patch-per-wall.md) applies for soft rivals. For globally real-analytic rival components the physically prescribed wall itself propagates across any limit point and excludes an unbounded line.

For a genuine spiral, at every physical parameter value of its full geometric extension it is an analytic immersed arc, away from a possible crossing of \(T(\infty)=1\). It cannot terminate at a finite point outside \(\Sigma\) while lying on a matching \(C^2\) soft rival: the wall is analytic there and equality of analytic arcs continues across that point. It cannot meet an isolated finite mark of \(\Sigma\), by [strict interior containment](disk-mark-interior-of-arbitrary-rival.md). The two remaining singular points \(\alpha,\beta\) correspond to zero and infinity in the changed coordinate; neither is attained at a finite value of the spiral's affine real parameter. Thus if it crosses \(T(\infty)=1\) the boundedness of the rival already rules it out. Otherwise the entire spiral in the punctured changed plane must lie in a single rival wall. At each limit end it winds an unbounded angle while approaching zero or infinity. Its image by \(T^{-1}\) has secant directions with more than one limiting tangent line at the associated finite endpoint \(\alpha\) or \(\beta\). Compactness and the \(C^1\) embedded-wall property forbid this. The same continuation is immediate for a globally real-analytic mixed rival, where the prescribed wall alone propagates the analytic spiral.

## 4. In fact the local patch itself is already circular or straight

The possible oblique spiral from Experiment 3 can also be excluded by the two actual mark orbits, without any regularity or compactness of the rest of the physical component. Write \(L=\log Q\), choose \(0<u<L\) representing \(\log b\) modulo \(L\), and put
\[
      \mathcal D=\big(L\mathbb Z\cup(u+L\mathbb Z)\big)+2\pi i\mathbb Z .
\]
The two cosets are distinct because no nonidentity reduced word fixes physical infinity. The first coset consists of even-word marks and the second of odd-word marks. Points of \(2\pi i\mathbb Z\) represent physical infinity itself. After the affine relation \(B=cA+b_0\) is known, use \(s=A\) as a new global complex continuation parameter, with projections \(T^{-1}(e^s)\) and \(T^{-1}(e^{cs+b_0})\). These are meromorphic on the whole \(s\)-plane. The original wall identity starts on an ordinary open patch there by the open mapping theorem and local analytic continuation. Consequently, at every \(s\in\mathcal D\setminus2\pi i\mathbb Z\) the target \(cs+b_0\) belongs to \(\mathcal D\). Indeed the physical source and finite target projections are always unramified in this parameter, so the same local mark matching applies; a target at physical infinity is already in \(\mathcal D\).

For \(s=nL+2\pi i m\), \(n\ne0\), vary \(m\) by one. Membership on the target gives \(\Re c\in\mathbb Z\). All coefficients in Experiment 1 have the same absolute value, so \(|c|=1\) and the only nonreal possibilities are \(c=\pm i\). In that case compare the target imaginary parts at \(nL\), \((n+1)L\), and \(nL+u\) for positive \(n\). It follows that \(L,u\in2\pi\mathbb Z\) and hence \(L\ge4\pi\). Fix any positive \(n\) and now vary \(m\) through all integers. The target real parts constitute an arithmetic progression of step \(2\pi\) contained in the two translates \(L\mathbb Z\) and \(u+L\mathbb Z\). Their density \(1/(2\pi)\) is at most \(2/L\), so \(L=4\pi\) and \(u=2\pi\).

As \(m\) increments by one, the two target word parities now alternate. The corresponding physical source mark is identical for every \(m\), and apart from at most one target at physical infinity all targets are finite. By the directional coefficient equality (1) in the \(s\)-parameter, the two possible target constants \(ik\gamma d/2\) and \(-ik\gamma\bar d/2\) must both equal the same \(cC\). This requires \(d=-\bar d\). But in that event the two source constants coincide and are the negatives of the two target constants, giving \(c=-1\), a contradiction. Thus \(c=1\) or \(-1\). On the real physical arc \(\bar A=cA+b_0\), so \(e^A\) lies on a ray or a centered circle without invoking continuation of the remaining physical wall. Its inverse Möbius image is a generalized circle.

**What worked.** The source and target traces have only two possible complex directional coefficients in the logarithm of the two-circle coordinate. Bounded transfer of those signed indicators imposes a finite set of derivative ratios at preimages of arbitrarily many fixed values. The second main theorem forces one of these ratios to hold identically, even for entire logarithms of infinite order. Comparing its action on the two distinct mark cosets then excludes oblique logarithmic spirals.

**What remains.** This addresses full-plane meromorphic patch parametrizations. General locally analytic patches whose maximal continuation has hyperbolic parameter surface may still avoid the two limit points and do not automatically meet the global counting hypothesis.
