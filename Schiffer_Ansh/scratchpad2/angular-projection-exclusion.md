# Finite angular projection outside a countable closed set

This is the angular estimate used by the [finite Laurent identification proof](finite-ratio-rigidity.md). It applies at a single arbitrary positive frequency and single arbitrary traveling plane. There is no frequency variation in the argument.

Write \(f(w)=aw+b_0+\sum_{\ell=1}^m b_\ell w^{-\ell}\), \(ab_m\ne0\), \(m\ge2\), with regular univalent unit exterior. Put \(X=f(w)\), \(Y=f^\#(v)\). Let \(\mathbf U=(U,U^*)^t\) denote the continued total and its reflected conjugate, with opposite incident planes. Use the log covers from the native exterior.

**Lemma.** Suppose points on one-dimensional analytic joint-zero germs of \(\mathbf U\), on arbitrary sheets, leave compact subsets of \((\mathbb C^*)^2\), with \(w/v\to b\in\mathbb C^*\). Then \(b\) belongs to a fixed relatively closed countable set. The assertion need not hold for isolated joint zeros.

After selection, either both parameters approach zero or both approach infinity. Use
\[
       X=(R/k)e^{i\theta},\qquad Y=(R/k)e^{-i\theta},\qquad \Re R\ge0 .
\]
Allow the change \(R\mapsto-R,\ \theta\mapsto\theta+\pi\). At the selected points \(|R|\to\infty\) and \(\theta\) can be chosen in a bounded complex set, with
\[
     e^{2i\theta}\longrightarrow
       (b_m/\bar b_m)b^{-m}\quad\text{or}\quad (a/\bar a)b
 \tag{1}
\]
respectively. These are ordinary local coordinates at each sufficiently late point.

## 1. The two inner inverse branches

Here and below the two inner inverses refer to the two characteristic variables, with all \(m\) inverse choices in each. Modulo complete log turns in the parameters there are finitely many choices. On each one the actual vector is \(\mathbf W+n\mathbf P\), with integer \(n\), where \(\mathbf P\) is the common log increment. This is the [period identity](schwarz-period-exclusion.md). All integer choices must be allowed.

For a fixed choice, \(\mathbf W\) and \(\mathbf P\) have the expansion
\[
 \sqrt R\,\mathbf W =
 e^{iR}\sum_{\ell=0}^N R^{-\ell}P_\ell(D)A^+
 +e^{-iR}\sum_{\ell=0}^N R^{-\ell}(-1)^\ell P_\ell(D)A^-
 +O_N(e^{|\Im R|}|R|^{-N-1}),
 \tag{2}
\]
\[
 D=\partial_\theta,\qquad P_0=1,\qquad
 P_{\ell+1}=\frac{D^2+(\ell+1/2)^2}{2i(\ell+1)}P_\ell .
\]
The vector amplitudes are entire and \(2\pi m\)-periodic. We do not assume a conjugation relation on other sheets. After division by \(1+|n|\) the expansion of \(\mathbf W+n\mathbf P\) is uniform in the integer, locally uniformly on the complex angle plane.

Here are details on uniformity and the needed lower growth. The [conic expansion, §1](cone-divisor-compactness.md) uses that the native total plus \(1/m\) times the physical scattered layer is single valued in \(X^{1/m},Y^{1/m}\) in the product of large annuli. Its double Laurent recurrence gives the regular modes \(J_q(R)e^{\pm iq\theta}\) for \(q\in m^{-1}\mathbb Z_{\ge0}\) with coefficients bounded by \(CB^q/\Gamma(1+q)^\eta\) for some \(\eta>0\), and for nonintegral \(q\) also \(J_{-q}\) modes with coefficients bounded by \(CB^q/\Gamma(1+q)\). A bounded number of physical log turns changes modal multipliers by unit factors and adds regular jumps to the compact layer. The estimates in that proof hold on the closed right half-plane after factoring out \(e^{|\Im R|}\). The finite starting orders in the order recurrence have uniform Hankel expansions there. For \(q\le |R|^{1/4}\) recurrence costs at most an exponential in the order times a fixed polynomial for each fixed remainder. For \(|R|^{1/4}<q\le |R|\) use the order recurrence for both kinds of modes, giving \(C^{1+q}e^{|\Im R|}\). For \(q>|R|\) use \(|J_q(R)|\le e^{|\Im R|}(|R|/2)^q/\Gamma(1+q)\) for the regular modes. For the singular modes recurrence costs at most \(C^{1+q}(1+q/|R|)^{1+q}e^{|\Im R|}\) in this last range. The factorial bounds make the tails negligible to all orders. The compact layer has bounded shifts of the radial argument on compact angular sets and uses the ordinary Hankel expansion. This proves (2).

For every integer and every fixed inner choice, **neither vector sign vanishes identically**. Here is a proof using only the integer angular modes. Start from conjugate inner Puiseux inverses on real \(R,\theta\), with \(\log X=\log(R/k)+i\theta,\ \log Y=\log(R/k)-i\theta\). Let \(S_1,S_2\) be the ordinary physical scattered and conjugate layers on this large physical pair, with their original determinations. The compensated totals \(T=U+S_1/m,\ T^*=U^*+S_2/m\) are conjugate on that real slice. Average at \(\theta+2\pi j,\ 0\le j<m\). In \(T\) this retains exactly the integer angular modes, which are regular \(J_n\) modes with integer powers of both \(X,Y\), by the terminating double Laurent recurrence. Thus this part of \(T\) is unchanged by independent physical log turns. Its leading amplitudes \(t^\pm\) satisfy
\[
                  t^-(\theta)=i\,t^+(\theta+\pi)
\]
by the phases of \(J_n\). Let \(F^+\) be the outgoing amplitude of \(S_1\), nonzero by Rellich, and \(F^-=iF^+(\theta+\pi)\) the incoming amplitude of the sum of outgoing and incoming layers with the same density. Every lift is obtained by integer turns of the physical logs, since \(m\) such turns in one variable produce one negative full turn in the corresponding parameter. If the sum of the physical log turns is \(l\), the first layer changes by minus \(l\) times this layer sum and the second by plus \(l\) times its conjugate.

Thus the integer projections of the two vector signs on a shifted determination, on real angles, are
\[
 \begin{pmatrix}t^+-(1-l)F^+/m\\ \overline{t^-}-l\overline{F^-}/m\end{pmatrix},
 \qquad
 \begin{pmatrix}t^-+l F^-/m\\ \overline{t^+}-(1+l)\overline{F^+}/m\end{pmatrix}.
 \tag{3}
\]
Vanishing of the first forces \(1-l=l\), and of the second \(-l=1+l\). Both are impossible.

Both scalar components are independent as solutions on each fixed sheet by continuation back to the exterior with opposite incident planes. A scalar combination with both leading signs zero would vanish identically. Indeed on a full real angular period every Fourier coefficient solves the radial Bessel equation and its two oscillatory coefficients would both vanish.

## 2. Measured amplitudes and their nondegeneracy

Use physical layers \(S_1=H^+[\mu]\), \(S_2=H^-[\bar\mu]\), absorbing constants into the densities, with \(H^\pm\) denoting the order-zero Hankel kernels of the two kinds. Write \(Q_1=J_0[\mu],Q_2=J_0[\bar\mu]\). Thus \(\mathbf P=(-2Q_1,2Q_2)^t\) in this convention. Put
\[
 F(\theta)=\int e^{-ik\widehat x(\theta)\cdot u}\,d\mu(u),\qquad
        \widehat x(\theta)=(\cos\theta,\sin\theta).
\]
This far amplitude is not identically zero. Up to fixed nonzero row and column factors the two amplitude columns of the measured pair have rows
\[
       (F(\theta),F(\theta+\pi)),\qquad
       (F^\#(\theta+\pi),F^\#(\theta)).
\]
In particular a vanishing leading determinant implies
\[
             |F(\theta)|=|F(\theta+\pi)|\quad(\theta\text{ real}).       \tag{4}
\]

The entries of the measured pair are independent. If \(Q_1=cQ_2\), then \(H^+[\mu]=cH^+[\bar\mu]\) in the exterior by far-field equality and Rellich. Hence \(S_1+cS_2=2cQ_2\) there. A combination of the two opposite planes plus \(2cQ_2\) would vanish on the rim. On its complexification \(X=f(w),Y=f^\#(1/w)\) the identity holds for all \(w\ne0\). As \(w\to0\) choose a ray making the first plane grow as \(\exp(c_0|w|^{-m})\), while the second decays. The regular layer has log modulus at most \(O(|w|^{-(m+1)/2})\), impossible.

Under (4), the quotient \(F(\theta+\pi)/F(\theta)\) has a zero or pole at a finite complex angle. For suppose it were everywhere holomorphic and nonvanishing. In \(\xi=e^{i\theta}\) it is \(\xi^l e^{H(\xi)}\) for \(H\) holomorphic on \(\mathbb C^*\). The circular mean of \(|\log|F||\) at radius \(r\) is bounded by \(C(1+r+r^{-1})\). The positive part has this bound by compact support, and the mean of \(\log|F|\) has an affine lower bound in \(\log r\) by convexity. The same absolute-mean bound holds for \(\Re H\). Taking Fourier coefficients as \(r\to\infty,0\) rules out all Laurent powers of \(H\) except \(0,\pm1\). The quotient times its value at \(-\xi\) is one, so \(l=0\) and its constant exponential is \(\varepsilon=\pm1\). By (4) the first harmonics are purely imaginary on the real circle. Thus for some real point \(p\),
\[
             F(\theta+\pi)=\varepsilon e^{2ik\widehat x(\theta)\cdot p}F(\theta).
\]
Rellich gives \(S_1(2p-x)=\varepsilon S_1(x)\) near infinity.

This would force central symmetry of the exterior map. Compare \(f(t)\) and \(2p-f(-t)\). Their scattered germs, the second obtained by reflection and multiplication by \(\varepsilon\), agree near infinity. Remove both sets of finite critical values and infinity from the base sphere. The two covers have the same stabilizer of the distinguished inverse sheet. Indeed along any based loop in this punctured plane the two scattered continuations agree, and for each representation the original germ returns exactly when its exterior sheet returns, by the [distinct-germ theorem and its multiplicity extension](../scratchpad/algebraic.md). Subtracting the single-valued incident and applying the reflection preserve distinctness. Here continuations use paired physical lifts, so the opposite log turns cancel. Matching lifted path endpoints gives a holomorphic covering isomorphism, extending over finite omitted fibers by removability in spherical charts. Its cluster set at a puncture is connected and contained in a finite fiber, and likewise for the inverse. The resulting Möbius map fixes infinity and zero by their different pole orders. The equal leading coefficients make it the identity. Thus \(f(t)=2p-f(-t)\). The scattered parity extends across the invariant exterior to the rim, where the incident plane would have the same parity. The nonconstant linear coordinate \(d\cdot x\) on a Jordan curve precludes this.

## 3. Two formal determinant tests

In (2) take the determinant of the two formal amplitude columns, including their inverse powers but omitting the exponentials. Denote its coefficients by \(D_0,D_1,\ldots\). Write \(A,B\) for the two leading vectors. The following computation applies both to the measured pair and to each fixed-sheet pair.

If \(D_0=D_1=0\) identically, \(A=cB\) meromorphically. At first order the recurrence gives
\[
                    (c\det(B,B'))'=0 .
\]
The constant primitive is nonzero, since a constant vector direction would annihilate both signs by one scalar combination, contrary to the independence and radial uniqueness above. Near any point write \(B=z^r B_0,\ A=z^s c_0 B_0\) in a centered variable with \(B_0\) nonzero there and \(c_0\) a unit. The primitive is divisible by \(z^{r+s}\), so \(r=s=0\). Thus \(c\) is holomorphic and nonvanishing. In the measured case this contradicts §2, since \(c\) is a nonzero constant times \(F(\theta)/F(\theta+\pi)\). In particular the measured \(D_0,D_1\) cannot both vanish identically.

For the fixed inner sheet suppose all determinant coefficients vanish. Write \(A=e^\phi V,\ B=e^{-\phi}V\) using an entire logarithm of \(c\). Then \(\det(V,V')\) is a nonzero constant and \(V''=qV\) for an entire scalar function \(q\). For clarity the next calculations compare for each column the formal ratio of its \(V'\) coefficient to its \(V\) coefficient. These ratios must coincide since the determinant is zero. Put \(s=\phi'\). The order-two coefficient of the first ratio is
\[
                     -q'/4-s''/2-ss'-s/2.
\]
This follows by applying \(P_1,P_2\) to \(e^\phi V\), using \(V''=qV\), and dividing by the scalar leading series. For the other ratio replace \(s\) by \(-s\). Thus \(\phi'''+\phi'=0\).

Translate the physical characteristics independently by fixed complex constants, \(X=X'+x_0,\ Y=Y'+y_0\). One has
\[
 R=R'+\tfrac{k}{2}(x_0e^{-i\theta'}+y_0e^{i\theta'})+O(1/R'),\qquad
 \theta=\theta'+O(1/R').
\]
Choose the constants to cancel the first harmonics of \(\phi\) with the added outgoing phase, and hence also for the incoming phase. The amplitude recurrence is unchanged. Indeed substituting the convergent coordinate expansions into each formal exponential solution of the translation-invariant equation gives that same unique recurrence in the new coordinates. The determinant remains zero as a formal series under substitution and multiplication of the columns by scalar units. The new leading vectors are constant multiples of \(V\).

Remove those constants. The \(V'\) coefficient at order two is \(-q'/4\) and at order three it is
\[
                \pm i(4q'''+6q q'+35q'/2)/48
\]
by the recurrence, since \(D^6V\) has \(V'\) coefficient \(4q'''+6q q'\). After division by the \(V\) coefficient the third-order ratio difference is \(i(q'''+4q')/6\). Thus \(q'''+4q'=0\). Write
\[
 q=\alpha+\beta e^{2i\theta}+\gamma e^{-2i\theta},\qquad
 \phi=\phi_0-ik\,p\cdot\widehat x(\theta)
\]
for a possibly complex \(p\). In the original physical coordinates use
\[
 L_p=(x_1-p_1)\partial_2-(x_2-p_2)\partial_1,\quad
 \partial_\pm=\partial_1\pm i\partial_2,\qquad
 \mathcal B=L_p^2-\alpha+(\beta\partial_+^2+\gamma\partial_-^2)/k^2 .
\]
This operator commutes with Helmholtz. On the original real inner cone \(L_p\) acts at leading order on either sign by \(D\mp\phi'\), while \(\partial_\pm^2\) act by \(-k^2 e^{\pm2i\theta}\) on both signs. These actions follow by polar differentiation, with derivative errors controlled on fixed complex neighborhoods by (2) and Cauchy estimates. Hence \(\mathcal B\) annihilates both leading signs since \(V''=qV\). By the radial Fourier argument, applying \(\mathcal B\) to the continued solution gives zero identically. Inverting the continuation back to the physical exterior preserves the equation, using paths avoiding the discrete critical points. But on a ray transverse to the incidence, \(L_p^2\) on the incident plane has a nonzero quadratic leading term in the distance. The other incident derivatives are bounded, and the scattered field and its indicated angular and spatial derivatives decay by the compact layer expansion. This contradiction excludes all-order determinant vanishing.

## 4. Inner points of a joint germ

Exclude the angular zeros of either leading vector sign on each of the finitely many inner residue choices and each integer shift. Also exclude those for the measured pair. These sets are discrete for fixed choices. Their union is closed countable, locally finite away from the measured zeros, since the leading vectors divided by \(1+|n|\) tend to the measured ones up to sign as \(|n|\to\infty\). Include the possible shift by \(\pi\).

Suppose a sequence of inner joint germs tends to an angle outside this set. By (2) the imaginary parts of \(R_j\) stay bounded, since otherwise a growing leading sign dominates. Pass to a subsequence fixing the finite inverse choices, with \(n_j\) fixed or tending to one signed infinity and \(e^{iR_j}\) converging to a nonzero value. In \(R=R_j+h\) on a fixed small product near \((h,\theta)=(0,\theta_*)\) the normalized vectors converge to
\(e^{ih}A_0(\theta)+e^{-ih}B_0(\theta)\), both vectors nonzero at the center and opposite there. Some scalar component has a simple radial root. The implicit function theorem and uniform convergence produce holomorphic radial graphs through the points on one common smaller angular disk. A nonconstant joint germ then forces the second equation along each entire graph by identity.

At such roots, bounded imaginary parts in (2) imply the determinant truncated through \(D_N/R^N\) is \(O_N(|R|^{-N-1})\), using normalized columns. If \(n_j\) is fixed this kills every coefficient successively, contrary to §3.

Otherwise normalize by \(n_j\) and use \(\mathbf P+\mathbf W/n_j\). We first obtain \(D_0=0\) for the measured pair, so (4) holds. Choose a generic center angle \(\theta_0\) in the disk with \(F(\theta_0)F(\theta_0+\pi)\ne0\). Write \(r_j\) for the graph radii there. After subselection the first translated normalized equation tends to
\[
            c_+e^{ih}F(\theta)+c_-e^{-ih}F(\theta+\pi)=0
\]
with \(c_+c_-\ne0\) and simple root zero at \(\theta_0\). Continue this root around a fixed loop based there encircling a zero or pole of the quotient from §2, avoiding the zeros of both functions. It returns displaced by \(L\pi\) for a nonzero integer \(L\). On the compact lifted path the roots are simple and bounded. Uniform convergence on finitely many overlapping boxes continues the perturbed roots too. The second equation continues by identity. The lifted angle returns without net change, and the radius stays within bounded distance of \(r_j\), so the inverse choices and integer at return are unchanged.

At the same angle we now have roots \(r_j\) and \(r_j+L\pi+o(1)\). Subtract the two determinant tests through order two. Dividing by the difference of reciprocal radii of magnitude comparable to \(|r_j|^{-2}\) gives \(D_{1,j}=O(1/|r_j|)\), since the coefficients are bounded and the two errors are \(O(|r_j|^{-3})\). This works at each generic center in the disk. Thus the measured \(D_1\) vanishes identically as well, contradicting §3.

## 5. Exterior points of a joint germ

Exclude the angular zeros of all four leading compact layer amplitudes, including the shift by \(\pi\). With the two kernel roots near one in the arguments \(R(1-u/X)^{1/2}(1-\bar u/Y)^{1/2}\), the actual scattered terms have the form
\[
     S_1=(1-l)H_1^+-lH_1^-,\qquad
     S_2=l H_2^+ +(1+l)H_2^-,\qquad l\in\mathbb Z.
\]
Here subscripts indicate the two densities. This is the [Hankel log shift](no-singular-characteristic-mass.md), subtracting \(2lJ_0\) for the outgoing and adding it for the incoming kernel. On a small angular disk about an unexcluded limiting angle,
\[
                  |H_a^\pm|\asymp |R|^{-1/2}e^{\mp\Im R}.
\]
At a joint zero \(S_1S_2=1\). For large \(|\Im R|\) the growing terms either have two nonzero coefficients, in which case they dominate and the product is at least \(c|R|^{-1}e^{2|\Im R|}\), or one growing coefficient vanishes. In the latter case \(l\in\{-1,0,1\}\) and the product is \(O(1/|R|)\), impossible. Thus
\[
                     |\Im R_j|\le C+\tfrac12\log|R_j|.
\]

Put \(\Lambda_j=(1+|l_j|)^2 e^{2|\Im R_j|}/|R_j|\), bounded below by a positive constant by the product. In fixed boxes with \(R=R_j+h\), the functions \((S_1S_2-1)/\Lambda_j\) converge along a subsequence to
\(A(\theta)e^{2ih}+B(\theta)e^{-2ih}+C(\theta)\).
This follows from the two Hankel expansions, whose scalar prefactors are bounded after the normalization. At least one of \(A,B\) is nonzero at the center. For bounded imaginary parts \(|l_j|\to\infty\) and both survive. For diverging imaginary parts both growing coefficients are comparable to \(1+|l_j|\), so their product survives. The zero at \(h=0,\theta=\theta_*\) has radial order one or two.

Isolate this zero on a small radial disk and shrink the angular disk. For large \(j\) the product equation has the same fixed positive number of radial roots inside, with multiplicity. The product of the first total over these roots is holomorphic in the angle by symmetric functions or the norm of multiplication modulo the prepared polynomial. It vanishes identically because the joint germ projects onto an open set by finiteness of radial fibers. Thus every angle in the disk has a joint zero with \(R=R_j+O(1)\), using the product identity and reciprocity of the incident exponentials. The integer \(l_j\) is fixed throughout this box. We need no choice of a single holomorphic radial root.

Let \(T_j=\Re R_j\). The log of the larger incident modulus at these roots is
\[
                    T_j|\Im\cos(\theta-\arg(d_1+i d_2))|+O(\log T_j).
\]
Select a point of this disk and a smaller open disk where the absolute imaginary part is uniformly smaller than at the selected point by some fixed positive amount. The four individual layers are polynomially bounded in \(T_j\). At the selected point one needs \(1+|l_j|\) at least the larger incident modulus divided by a polynomial. On the smaller disk the formulas \(S_1=H_1^+-2l_j Q_1,\ S_2=H_2^-+2l_j Q_2\) therefore give \(Q_1,Q_2=O(e^{-c T_j})\) at the joint roots with some \(c>0\). The imaginary parts of the radii there stay bounded, since otherwise the two Hankel pieces of \(Q_1\) have different exponential sizes and its growing amplitude is bounded below. Applying (2) to the measured pair with these exponentially small residuals gives \(D_0=D_1=0\) on the smaller disk and hence identically. This is the contradiction of §3.

## 6. The exceptional ratio set

Use (1) to project all the excluded angles, taking all \(m\) roots in the first case and restricting real angle parts to one closed period of length \(2\pi m\). A compact subannulus of target values requires only a compact angular rectangle. The inner excluded union is closed there by the normalized convergence in §4, and the exterior zeros form a finite union of discrete sets. Their projected set is therefore relatively closed and countable. Sections 4 and 5 exclude all remaining ratios, proving the lemma.
