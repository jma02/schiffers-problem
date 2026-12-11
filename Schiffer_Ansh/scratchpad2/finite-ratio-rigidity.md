# Every finite Laurent exterior is identified against arbitrary planar sound-soft rivals

Let \(D\) be the filled Jordan solid whose exterior conformal map
\[
 f(w)=aw+b_0+\sum_{\ell=1}^m b_\ell w^{-\ell},\qquad a\ne0
\]
is regular and univalent on the closed unit exterior. Let \(K\) be any bounded nonempty one-sided \(C^2\) sound-soft solid with connected exterior. Its material may have any number of components. For each specified \(k>0\) and each specified \(d\in\mathbb S^1\), equality of the two full complex far-field columns implies \(K=D\).

The new step concerns transcendental walls. We project a complex curve containing a wall arc onto the ratio of its two parameters. We first prove that the projection has finite degree outside a closed countable subset of the punctured plane. Symmetric functions of its fibers then force algebraic dependence. We require no bound on the number of analytic branches of a rival at infinity and no topological finiteness of the complex curve.

## 1. Continuation from a proposed wall

After removing zero end coefficients, \(m=0,1\) are covered by the [disk](../scratchpad/soft-disk-angular-fibers.md) and [ellipse](../scratchpad/soft-ellipse-all-k.md) arguments. Suppose \(m\ge2\), \(ab_m\ne0\). By the [principal inverse and optional oval result](essential-cycles-and-optional-ovals.md), every matching wall admits a continuous injective lift to the real zeros of the native total on \(\mathbb C^*\). Choose a regular open subarc avoiding the finitely many critical parameters. There is a nonempty real analytic subarc since a nontrivial scalar quadrature has harmonic leading form at its zeros and its multiple zeros are locally isolated. Complexify in independent parameters \(w,v\) with
\[
          X=f(w),\qquad Y=f^\#(v),\qquad
          f^\#(v)=\overline{f(\bar v)} .
\]
On the real lift \(v=\bar w\). The two continued totals, the physical one and its reflected conjugate, vanish on this complex germ. They are a vector \(\mathbf U\) on the product of log covers. One positive log turn in either coordinate adds the same vector \(\mathbf P(X,Y)\) of regular Bessel potentials by the [period identity](schwarz-period-exclusion.md).

Pull back the [nonzero entire equation for rival walls](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/entire-equation-for-rival-walls.md) by \(f,f^\#\). It is nonzero by openness. Take a closed irreducible analytic component containing the germ in \((\mathbb C^*)^2\), and its reduced normalization \(S\). Normalization is proper over this closed curve. Both zero identities continue by holomorphic identity to the universal cover of \(S\), with their actual logarithmic determinations. The map
\[
                          q=w/v:S\longrightarrow\mathbb C^*
\]
is nonconstant. Otherwise the original real parameter arc is radial, so the real total vanishes along a full parameter ray to infinity, impossible.

We use the accompanying [angular exclusion proof](angular-projection-exclusion.md). It shows that for a sequence of points on one-dimensional joint-zero germs leaving all compact subsets of \((\mathbb C^*)^2\), a limit \(q\to q_0\in\mathbb C^*\) must lie in a fixed relatively closed countable set \(B\). This is a pointwise assertion. It requires no a priori angular charts on the sequence.

## 2. Projection and finite exceptional values

Call a target value good if the projection is proper over some neighborhood of it. The bad set \(E\) is relatively closed and contained in \(B\). Indeed failure of local properness gives a sequence outside successively larger compact sets in \(S\), projecting to the value in the limit. Use properness of normalization and angular exclusion. The complement of a closed countable set in \(\mathbb C^*\) is path connected, for instance by taking two segments via a point off countably many lines. The projection has one finite positive degree \(N\) there by local constancy of multiplicity for proper nonconstant holomorphic maps and openness. This counts all sheets, even if the restricted source is disconnected.

### A nontrivial period on the curve

Suppose that \(\mathbf P\) is not identically zero on \(S\). Then
\[
                              L=\log w+\log v
\]
is single valued on \(S\). A loop would change the zero vector by the sum of the two winding numbers times \(\mathbf P\), so comparison of germs forces the sum to vanish.

In this case \(E\) is empty. Otherwise \(E\) has an isolated point \(q_0\), by the Baire theorem on this countable locally compact space. There are at most \(N\) points over \(q_0\), counted with multiplicity, since any finite collection consumes that many nearby sheets in disjoint charts. Separate all these local sheets on a sufficiently small disk about \(q_0\), using local coordinates in which \(q-q_0\) is a power. On the other sheets over the punctured disk the image escapes compact subsets of \((\mathbb C^*)^2\) uniformly as \(q\to q_0\). A compact cluster would give an additional point by properness of normalization. Because \(q_0\) is finite and nonzero the remaining sheets separate into groups on which both moduli tend uniformly to infinity or both to zero. These groups cannot mix on a sufficiently small punctured disk. The sum of \(L\) in a nonempty group, counting multiplicities, is single valued and holomorphic on that punctured disk, including at branch values by local symmetric functions. Its real part would tend uniformly to one signed infinity, impossible since the circular mean is the real part of its constant Laurent coefficient. Hence no other sheets remain and \(q_0\) is good, a contradiction.

### A vanishing period on the curve

If \(\mathbf P\equiv0\) on \(S\), the zero identities hold on every logarithmic determination. For \(q\) in any compact subannulus of \(\mathbb C^*\), \(|v|\) is bounded above. Otherwise both physical coordinates go to infinity at comparable rates on exterior determinations. Choose \(R=k\sqrt{XY}\) with nonnegative real part, and Hankel arguments
\[
            R(1-u/X)^{1/2}(1-\bar u/Y)^{1/2}
\]
for all source points \(u\), with both parenthetical roots near one. This is possible by choosing the sum of log turns. The outgoing and incoming layers have bounds \(C|R|^{-1/2}e^{\mp\Im R}\), since the arguments differ from \(R\) by bounded amounts. Their product tends to zero but must equal one by cancellation of the reciprocal incident factors.

The elementary symmetric functions of \(v\) over the good set are consequently locally bounded across \(E\). They extend holomorphically to \(\mathbb C^*\). Indeed the set where such a function lacks a local extension is relatively closed and countable. If nonempty it has an isolated point, removable by the local bound, which persists at already extended points by density.

## 3. Growth when the period vanishes

Write \(\delta=d_1+\mathrm i d_2\). On the two exterior inverses with \(|w|,|v|\) both large and with the sum of turns of magnitude at most \(J\), the absolute Hankel series gives
\[
       |\Im(\bar\delta X+\delta Y)|\le
              C(1+\sqrt{|XY|}+\log(2+J)).
 \tag{1}
\]
Indeed log moduli of the two layers obey this bound by the compact source representation and the period formula. One of the two incident moduli equals \(\exp(k|\Im(\bar\delta X+\delta Y)|/2)\).

For \(|q|\) sufficiently large choose bounded turns. For \(|v|\ge C_0\), \(C_0\) fixed sufficiently large, (1) gives \(|\Im(\bar\delta aw)|=o(|w|)\) uniformly, since \(|w|=|q||v|\). Thus \(\Re((\bar\delta aw)^2)\ge c|w|^2\). For the remaining roots \(|w|\le C_0 |q|\). In particular
\[
     \Re\sum_{\rm fiber}(\bar\delta a w)^2
                \ge c\sum_{\rm fiber}|w|^2-C|q|^2 .
\]
The left side is the real part of a single-valued holomorphic function on \(\mathbb C^*\) by §2, since \(w=qv\). Its circular mean is constant. Hence the circular means of \(\sum |w|^2\) are \(O(|q|^2)\). Here the unordered tuples extend continuously over \(E\) as roots of the associated monic polynomial. The sum of squares is subharmonic, by holomorphic branches off the discriminant of the distinct factors and continuity across it. Equivalently apply local Puiseux parametrization of the reduced roots with their multiplicities. Area submean on disks of radius \(|q|/2\) gives the same bound pointwise. In particular \(|v|=O(1)\) at infinity. Interchanging the coordinates gives \(|v|=O(1/|q|)\) at zero. Thus the monic equation of \(v\) has Laurent polynomial coefficients.

## 4. Growth when the period is nontrivial

The \(N\) values of \(L\) satisfy a monic polynomial
\[
                   Z^N+\sum_{\ell=1}^N c_\ell(q) Z^{N-\ell}=0
\]
with holomorphic coefficients on \(\mathbb C^*\). We show all are bounded at infinity. This argument permits arbitrarily many branch points.

If some coefficient is unbounded there, put
\[
 u(x)=\log\max\big(1,\ \max_{\ell,\ |q|=e^x}|c_\ell(q)|^{1/\ell}\big).
\]
This is convex by three circles. With only poles and removable singularities, \(u(x)=\lambda x+C+o(1)\) with \(\lambda>0\). Otherwise \(u(x)/x\to\infty\) by the unbounded positive Laurent orders. In either case take \(x_j\to\infty,\lambda_j\ge c>0\) with
\[
               u(x_j+s/\lambda_j)=u(x_j)+s+o(1)
\]
uniformly on fixed compact real intervals. For poles use \(\lambda_j=\lambda\). For unbounded right slopes, divide their values into geometric bands of ratio \(1+\epsilon\) and discard length \(K/l\) at each end of the interval belonging to a band of lower slope \(l\). The discarded total on any far tail is finite for fixed \(K,\epsilon\). Thus the right slopes \(\lambda_j=u'_+(x_j)\) vary by factors tending to one over \(|s|\le K\) on this scale, by diagonal selection and integration.

Choose maximizing \(q_j\), set \(T_j=e^{u(x_j)}\) and \(q=q_j\exp(\zeta/\lambda_j)\). After selection on compact disks in the whole \(\zeta\)-plane,
\[
           c_\ell(q)/T_j^\ell\longrightarrow A_\ell\exp(\ell\zeta)
\]
with not all \(A_\ell\) zero. Indeed normal limits have modulus at most \(\exp(\ell\Re\zeta)\). Multiply by \(\exp(-\ell\zeta)\) and apply Liouville. At least one normalized coefficient attains modulus one at zero. The multisets of roots \(L/T_j\) therefore converge uniformly on compact disks to \(b_s e^\zeta\) for fixed constants \(b_s\) with at least one nonzero. Choose such a constant \(b\) and a disk with \(\Re(b e^\zeta)>c_0>0\) on its closure. Its root cluster, including multiplicities of \(b\), separates from all others. Its sum is continuous, indeed holomorphic by contour power sums.

For every member of this cluster,
\[
       \log|w|=(\Re L+\log|q|)/2,\qquad
       \log|v|=(\Re L-\log|q|)/2 .
\]
Both exceed \(c_0 T_j/4\) for large \(j\), since \(x_j=o(T_j)\). Also \(|v/w|\to0\) uniformly. In (1) the actual sum of turns has magnitude \(O(1+T_j)\), by the definition of \(L\). Therefore \(|\Im(\bar\delta aw)|/|w|\to0\). Using \(w^2=q e^L\), this puts
\[
                 \Im L+\arg q+2\arg(a\bar\delta)
\]
within \(o(1)\) of \(2\pi\mathbb Z\), with a continuous determination of \(\arg q\) on the scaled disk. Sum over this whole cluster. The sum is continuous on a connected disk and uniformly within \(o(1)\) of that lattice. Its oscillation tends to zero. The variation of \(\arg q\) is bounded, so the oscillation of the sum of \(\Im L/T_j\) tends to zero. This contradicts the nonconstant imaginary part of a positive multiple of \(b e^\zeta\).

Exchanging the two coordinates proves boundedness also at zero. All coefficients are constant on the sphere. Thus \(L\) is constant on the connected normalization and \(wv\) is constant.

## 5. Returning to the physical wall

In either case \(w,v\) are algebraically dependent. For §3 substitute \(q=w/v\) in the monic equation and clear powers, using the invertible rational change \((q,v)\leftrightarrow(w,v)\). The resulting relation holds by continuity on the original germ. The rational functions \(X=f(w),Y=f^\#(v)\) are consequently algebraically dependent as well. A nonzero polynomial relation gives a nonzero real polynomial in the physical coordinates by taking a suitable real or imaginary part. The [single algebraic arc theorem](no-algebraic-arc-on-any-distinct-principal-wall.md) forces this boundary component to be the original rim. Repeat for each component. There can be only one, and the two filled solids are equal.

The proof requires a finite Laurent chart for the true obstacle. The projected curve, the period rule and the inner conic asymptotics used in angular exclusion are specific inputs. An arbitrary \(C^2\) chart need not have them.
