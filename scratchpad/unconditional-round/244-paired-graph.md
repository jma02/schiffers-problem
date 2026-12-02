# Opposite graph contacts at 2.23 and a four-contact obstruction at 2.367

Take wavenumber one, center the native disk at zero and use the incident plane \(e^{ix}\). Write \(Y\) for the [fitted 2.225 comparison graph](237-native-radius.md). At native radius \(a=223/100\), two contacts with this graph are incompatible throughout the following product of regions. The upper point is \((x_+,Y(x_+)+e_+)\) and the lower point is \((x_-,-Y(x_-)-e_-)\), where
\[
 27/8\le x_\pm\le7/2,\qquad |e_\pm|\le1/16,\qquad e_++e_-\ge0.
\]
Each is assumed to have the tangent of its graph and the supporting-curvature inequality at a maximum of the vertical excess. The two abscissas, offsets and curvatures can differ. The test uses all angular orders and the physical complex monopole, with its phase and modulus unrestricted. It applies to every smaller native disk by inclusion. The patch alone does not give a uniform uniqueness statement at 2.23.

For the upper graph take \(v=(-Y',1)\), \(\tau=(1,Y')\). Reflect these two vectors across the incidence axis for the lower graph. Each physical contact imposes the three complex equations
\[
 U=U_\tau=0,\qquad (1-\rho) U_{\tau\tau}-\rho U_v=0,
 \qquad -Y''/(1+(Y')^2-Y'')\le\rho\le1.
\]
The quotient uses the unnormalized vectors. The previous wall lemma gives the equations also at a singular contact, where the first two derivatives in the third equation both vanish. Values of \(Y''\) at a knot are handled separately on each adjacent panel. The verifier rounds the curvature lower bound down separately on each spatial product. [Curved contact and lower curvature bound](216-curved-graph.md)

## A positive matrix for both contacts

Use the physical complex cosine and sine coefficients, weighted by two at each positive order and by one for the monopole. For each real phase \(\phi\), phase anisotropy \(0\le\eta<1\) and optical multiplier \(\lambda\), the combined necessary native energy inequality has a quadratic block \(M_n\) and linear half-column \(l_n\) in the rotated real and imaginary coefficients. The sine half-column vanishes. We use rows where \(M_n>0\) at all positive orders; the monopole block may be indefinite. Write \(h=(1,\Re(e^{i\phi}b_0),\Im(e^{i\phi}b_0))\). Order zero supplies a real symmetric form \(H_0\) on \(h\). The verifier encloses the blocks for each proposed multiplier and uses the existing positive-order inverse bound on the infinite tail. [Phase and optical identities](180-quadrature-budget.md) · [Conditional monopole completion](208-conditional-monopole.py)

Collect the upper and lower primitive complex readings \((U,U_\tau,U_{\tau\tau},U_v)\) as 16 real rows. Reflecting the lower site preserves its incident and cosine columns and reverses its outgoing sine columns. Write \(D\) for the 16-by-3 affine contribution of the incident plane and the monopole. For fixed independent curvatures, a real matrix \(W\) assigns a multiplier \(Wh\) to these readings, using only their six vanishing combinations. Add twice their real pairing with \(Wh\) to the energy. On completing each positive-order square its lower form becomes
\[
        H_0+W^t D+D^tW-\sum_{n,j}2 B_{n,j}^t M_n^{-1}B_{n,j}.
\]
Here \(B_{n,j}\) is the coefficient of the linear term after adding the wall multipliers, including \(l_ne_0^t\) for a cosine order. Contributions of both walls enter the same \(B_{n,j}\) before the square is taken. A positive definite lower matrix contradicts the native energy for every monopole. The candidates for \(W\) come from finite Gram solves with several diagonal regularizations. Acceptance uses only the subsequent outward matrix check, so proposal accuracy and conditioning do not enter the proof.

Orders through 24 are retained. For omitted orders bound the norm of the wall column from each site by the sum of its primitive multiplier moduli times the derivative-growth factors of the curved-wall test times \(\sqrt{T_{2,4}}\). Add these two bounds, and also the incident energy half-column bound \((\lambda+1+\eta)\sqrt{T_{0,0}}/2\) in the constant coordinate. If the three resulting bounds are \(p_j\), the discarded part of the quadratic form is bounded above by \(3(1-\eta)^{-1}\sum p_j^2 h_j^2\), by Cauchy–Schwarz on the three monopole coordinates. This is subtracted from the diagonal. The full interval matrix is tested by strict diagonal dominance after a floating-point congruence. Positive definiteness of the congruence itself verifies that its change of coordinates has full rank. The small dense matrix products enclose binary64 rounding in the center and radius using \(2^{-40}\) times the absolute product, plus a subnormal allowance. No product has more than 96 terms, for which the usual accumulated roundoff bound is below \(2^{-40}\). Other interval operations use directed endpoints. [Verifier](244-paired-graph.py) · [Tail moments](172-jet-cert.py)

## Interpolation in both locations and curvatures

On a quadratic panel put \(G=|Y''|\), \(L=\max\sqrt{1+(Y')^2}\), and \(M_j=|H_j^{(1)}(r_{\min})|\). Consider a cosine or sine primitive of derivative order \(d\in\{0,1,2\}\). The Cartesian derivative recurrence and Nicholson monotonicity bound its multilinear directional derivative by the product of direction lengths times the corresponding shifted \(M_j\). Differentiating along \((x,Y(x)+e)\), including the first derivatives of the directions and the acceleration of the graph, gives
\[
 |\partial_x^2 J_d|\le L^{d+2}M_{n+d+2}+(1+2d)G L^d M_{n+d+1}
                         +d(d-1)G^2L^{d-2}M_{n+d}.
\]
In the offset direction \(|\partial_e^2J_d|\le L^d M_{n+d+2}\). For the plane use the same bounds with all \(M_j=1\). Bilinear interpolation in \((x,e)\) therefore gives a common convex combination of four endpoint symbols up to the two derivative bounds times the respective squared interval lengths divided by eight. Inflate each endpoint by those errors. Combining both sites uses 16 spatial vertex combinations. At a fixed physical \(h\) the signed completed lower form is concave in the joint symbols and in the two curvature transfer coefficients separately. The verifier keeps the same dual on the four vertices of each curvature rectangle and on every spatial vertex, then tests the positive matrix at each. Spatial subdivision discards only products whose offset sum is strictly negative; reflection exchanges the two sides.

The full-offset product over \([27/8,7/2]^2\) required 110 accepted spatial products and 2,167 curvature rectangles, at curvature depth at most six. The smaller full-offset region \(|x_\pm-17/5|\le1/64\) independently required eight accepted spatial products and 184 curvature rectangles. In the smaller product \(|x_\pm-17/5|,|e_\pm|\le1/128\) the sign condition on the sum of offsets can be dropped; one spatial product and 13 curvature rectangles suffice.

## Two finite columns delimit contact-only arguments at 2.367

At \(a=2367/1000\) there are two examples of a **single deterministic outgoing vector** satisfying the exact optical equality, every native real-phase inequality and all the indicated complex contact equations simultaneously. They concern the coefficient relaxation. Realization by a sound-soft native obstacle and actual finite wall arcs would require additional conditions.

* At \((\pm31/8,0)\) the trace of the total pressure on the centered radius-\(31/8\) circle has vanishing derivatives through order three at both sites. Both normal derivatives exceed \(0.1429\) in modulus and the native energy satisfies \(Q+|C|<-0.1003\). The separation \(31/4\) already requires enclosing radius at least \(31/8>3.807\).
* At the four points on the radius-\(13/4\) circle with \(\cos\theta=\pm127/128\), the value and first two circular derivatives all vanish. Both axes of opposite supports clear 3.10 and are separated, modulo \(\pi\), by \(2\arccos(127/128)>1/6\). Every normal derivative has modulus greater than \(0.1308\), and \(Q+|C|<-0.0074\). All four contacts have the supporting circle's strictly positive curvature in their second jet.

For a cosine-only outgoing column at radius \(r\), the circular trace is \(f(X)=e^{irX}+\sum_{n=0}^N w_n b_n H_n^{(1)}(r)T_n(X)\), where \(X=\cos\theta\) and \(T_n\) is the Chebyshev polynomial. Impose \(f^{(j)}(\pm X_0)=0\) through \(j=q-1\), with \(q=2,3\) respectively. At \(X_0=1\) these double roots give circular vanishing through order three. Fix the coefficients above order \(2q-1\) to dyadic values except for one small real variation. The remaining Chebyshev amplitudes are uniquely determined by two-point Hermite interpolation at \(\pm X_0\). Fraction elimination in that matrix and interval Hankel evaluation give the rigorous phase and normal bounds on the entire variation interval. The optical residual has opposite signs at its ends, so one exact optical root realizes all the stated conditions. The two examples use different outgoing vectors. [Verifier](244-common-columns.py) · [Coefficient data](244-common-columns.json) · [Opposing-support necessity](219-opposite-supports.md)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/244-paired-graph.py --cover --center 55/16 --width 1/16 --offset 1/16
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/244-paired-graph.py --corners
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/244-common-columns.py
```
