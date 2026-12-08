# The affine rim inequality excludes a forward support box at 2.301

Take native radius \(a=2301/1000\), \(k=1\), and incidence \(e^{ix}\). Throughout the closed rectangle
\[
 x\in[50063/8192,51285195/8388608],\qquad y\in[25/256,51/512],
\]
and for **every** \(0\le\rho\le1\), no physical native column can satisfy
\[
 U=U_y=(1-\rho)U_{yy}-\rho U_x=0 .
\]
This includes the critical endpoint. The rectangle doubles both the width and height of the first unresolved terminal box in forward parent \((1,0,3)\) of the 323 replay, retaining its lower-left corner. That original box was \([50063/8192,102549707/16777216]\times[100/1024,101/1024]\). The exclusion uses the same preliminary geometric enclosure as the axial stage. The full forward parent now passes by the sixteen-tile replay below. The [rear rectangle](330-rear.md) also passes. The [complete enclosure](332-native-radius.md) now includes the preliminary Cartesian and fitted-wall checks at this radius. [Original open cells](323-native-barrier.md#partial-replay-at-2301) · [Verifier](328-weighted-forward.py)

The original radius-2.301 quadratic forms from 305 give 43 curvature leaves after pooling the four existing ridge choices where necessary. The verifier enumerates every remaining projective box at depth seven. The three remaining cells of the doubled spatial rectangle all lie in chart zero. Their rectangular hull is
\[
 \rho\in[0,1/256],\quad
 \Re(b_0-C)\in[-1/4,-15/64],\quad
 \Im(b_0-C)\in[11/32,7/16],\quad C=-9/8-3i/8 .
\]
On the entire hull the new affine defect exceeds \(1/100\) for every outgoing completion satisfying the readings. The computed interval lower endpoint exceeds \(0.0162\). This also certifies all intervening monopoles and curvatures within the hull. [Unweighted curvature and projective forms](250-forward-projective.py) · [Projective chart subdivision](230-projective-monopole.py)

**The full forward rectangle.** The original axial checker covers the outer half of \([50063/8192,3224715/524288]\times[0,1/8]\). Partition the whole parent into sixteen rectangles by four successive bisections. Inside each, try the original check first. On a small box that survives, subdivide the original curvature and angular parameters, and apply the weighted work inequality to every remaining interval. The full replay closes 302 spatial leaves. It uses the weighted check on 92 spatial boxes, covering 653 remaining angular and curvature boxes with defect greater than \(1/1000\). Together with the separate rear calculation this covers all 57 axial rectangles at \(2.301\), conditional on the preceding geometric supports. Run `329-forward-parent.py --jobs 8` in the same environment as the single-box verifier below. [Full forward replay](329-forward-parent.py)

## The weighted quadratic and its lower bound

Use the real orthonormal basis \(1,\sqrt2\cos n\theta,\sqrt2\sin n\theta\) for probability rim measure. Let \(F,G\) denote the complex total trace and conormal coefficients, let \(B\) be the outgoing Hankel coefficients in that same basis, and let \(v_n\) be one at order zero, \(\sqrt2\) on positive cosine modes and zero on sine modes. Thus \(F_n=v_ni^nJ_n(a)+H_n(a) B_n\), with \(n\) denoting absolute order. Let \(h=1+(2/25)x\), \(\kappa=628/625\), \(D=\Lambda_{B_a,\kappa}\), \(K=\operatorname{diag}(7/8,1/8)\) on real and imaginary parts, and let \(H\) now denote rim multiplication by \(h\). The real scalar
\[
 T=\langle HF,DHF\rangle_K-\langle HF,HG\rangle_K
       +\tfrac58\sum_n\bigl(|B_n|^2+\Re(\overline{v_ni^n}B_n)\bigr)
\]
must be nonpositive. The last sum is zero by the optical identity and the two individual real-clock inequalities have the opposite sign. The conormal of an outgoing perturbation is \(\Gamma_n F_n\), \(\Gamma_n=H_n'(a)/H_n(a)\). All operators here use the measured frequency except the known empty-disk normal map \(D\). [Affine native-disk inequality and high-mode bound (4)](326-contact-moment.md)

Write \(X_n=\sqrt{1+n}\, H_n(a) B_n\). Fix its complex monopole and the constant coordinate of the quadratic; real and imaginary parts of each positive cosine and sine coordinate remain free. On differences in those coordinates, the homogeneous part \(Q\) obeys
\[
                          Q(X)\ge \tfrac1{100}\sum_{n\ge1}|X_n|^2.       \tag{1}
\]
Indeed, for \(n\ge25\) the real affine-tail estimate (4) of 326 bounds the pure tail by \((c/a)(25/26)\sum\|X_n\|_K^2\); the positive optical part can be discarded. The verifier checks the Hankel seed, the positive normal eigenvalues, and \((c/a)(25/26)>8/100+3/40\), using \(\sqrt7<53/20\). Reserve \(8/100\) of the \(K\)-norm to give (1) on the tail. Only orders 25 and 26 couple across the truncation at 24 because the quadratic has bandwidth two. If \(C_{LH}\) is the resulting matrix, completing squares subtracts \(C_{LH}[(3/40)K]^{-1}C_{LH}^{T}\) from the finite Hessian. A floating Cholesky factor \(P\) serves as a witness only. The verified row-sum norm of the reduced matrix minus \(PP^T+(2/100)I\) is below \(1/1000\). This proves (1). The finite matrices include the cosine order-one coupling to the constant output of \(H\).

Choose a reference outgoing vector \(v\) supported through order 15, with the actual monopole, and six real contact multipliers \(d\), all of magnitude below eight. The remaining reference coordinates and the multipliers are dyadics chosen by a finite saddle solve in each of the 24 by 24 monopole subboxes of the residual hull. Let \(W\) encode the three complex readings in real coordinates, including the incident column, and let \(A\) be the augmented matrix of \(T\) (including its linear term). At a contact the augmented quantity \(T+2d^TWX\) equals \(T\), using homogeneous notation for \(X\) with last coordinate one. Expanding at \(v\) and applying (1) gives the lower bound
\[
 v^TAv+2d^TWv-100\|(Av+W^Td)_{n\ge1}\|^2 .                          \tag{2}
\]
This expression is concave in \(W\) for fixed \(A,v,d\). The 250 bilinear spatial interpolation encloses the exact primitive contact matrix in the convex hull of its four inflated corners. Interpolating between the endpoints of the curvature interval then gives a convex combination of eight corner matrices, since the reading is affine in \(\rho\). The minimum lower bound at these eight interval corners therefore applies throughout the cell. The same reference is used on all eight corners of its monopole subbox.

## The two infinite remainders

Put \(L_n=(a/2)^n/n!\) and take the radial anchor \(r_0=6\), strictly below the entire box. For \(n\ge25\), each normalized outgoing contact symbol, before scaling by \(1/\sqrt{1+n}\), is bounded by \(\sqrt2|H_{n+2}(6)/H_n(a)|\). The first and second Cartesian derivatives are combinations of shifted outgoing cylindrical harmonics with sum of absolute coefficients at most one. This also applies to their convex curvature combination. Nicholson monotonicity in order and radius and the two angular harmonics give the bound. The ratio of successive majorants is at most
\[
 q=\frac{2(25+2)/6+c_6}{2(25)/a-c_a}<1/2 ,
\]
where \(c_x\) is the elementary uniform previous-order Hankel quotient bound at order 24. The displayed ratio bounds all later ratios since it decreases with the order. Let \(u\) be the verified upper bound for \(|H_{27}(6)|^2\) and \(l\) the verified lower bound for \(|H_{25}(a)|^2\); the script checks \(u/[l(1-q^2)]<10^{-12}\). Six real multipliers contribute at most \(6\cdot8\) in each of four real tail coordinates. With the factor two for separating the contact contribution from the rest of the gradient, their total squared tail bound is
\[
                  \frac{4\cdot2\cdot2(6\cdot8)^2}{26}\,
                              \frac{u}{l(1-q^2)} .
\]

Above order 24 the reference has only the incident plane. Its trace is bounded by \(\sqrt2 L_n\) and its conormal by \(\sqrt2 L_{n-1}\). The three terms of the half gradient of the weighted work on raw trace coordinates are \(HDKHF\), \(-KH^2G/2\), and \(-\Gamma^*KH^2F/2\); divide each by \(\sqrt{n+1}\) for the normalized coordinates. The sum of their magnitudes per real coordinate is bounded by \(100(n+2)L_{n-3}\), using \(|D_n|\le n/a\), \(|\Gamma_n|\le(n+1)/a\) in the participating high orders and the high-order row sum \(1+2a/25\) for \(H\). The optical half gradient is bounded by \(1/|H_n(a)|\), whose successive upper-bound ratio is below \(1/10\). The squared sequence \((n+2)^2L_{n-3}^2\) has successive ratio below \(1/4\). The script adds the two resulting geometric series with factor 16, allowing four real coordinates, separating the weighted and optical gradients, and combining them with the contact gradient. The sum of all three squared-tail bounds is below \(10^{-8}\).

The reference energy computed through order 27 may differ from the exact energy only in the high incident terms, including the last row of the finite rim multiplier. For either its full or truncated version, \(|(HF)_n|\le2L_{n-1}\), \(|(HG)_n|\le2L_{n-2}\) there. Only cosine incident modes occur. Thus even both versions together cost less than \(100(27)^2L_{22}^2/(1-1/4)<10^{-8}\). The contact constant is computed from the exact plane and the retained scattered reference, and the reference optical sum is finite. Subtracting \(10^{-8}\) from the constant in (2) and adding \(10^{-8}\) to its squared gradient still leaves more than \(1/100\). Strict slack and continuous dependence on the reporting radius permit a decreasing free rim for an obstacle touching its bounding circle.

Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/328-weighted-forward.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/328-weighted-forward.py --outer-half --jobs 4
~~~
