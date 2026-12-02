# Third tangential readings at a soft-wall contact

At native radius \(457/200=2.285\), the unsigned contact tests close for every monopole and admissible curvature on the eleven forward 279 panels across \([13/8,21/8]\) with uniform lift \(7/512\). This reduces the central lift in 283 by one eighth. The 44-piece interval replay uses 1,399 spatial rectangles, 9,831 curvature leaves and 2,558,587 projective nodes. The new rows adjust the phase and trace multipliers in the existing second-order contact test. [Interval verifier](284-lowered-walls.py) · [Multiplier data](284-lowered-rows.json) · [Manifest](284-lowered-replay.tsv)

A third tangential reading closes a separate zero-lift contact box on the left side of \(x=15/8\). Write the local comparison graph as \(y=G(x)\), and put \(w=1/65536\). At every location satisfying
\[
15/8-w\leq x\leq15/8,\qquad 0\leq y-G(x)\leq w,
\]
the certificate excludes a supporting contact for the full admissible curvature range and all common complex monopoles. Reflection gives the corresponding lower contact exclusion. [Third-order interval verifier](284-third-jet.py)

## A real wall derivative can be eliminated

Let \(U\) be the complex total pressure and let the actual wall be \(y=f(x)\), with common tangent \(\tau=(1,s)\) and wall second derivative \(k\) at the point. If \(U_y\ne0\), some real quadrature of \(U\) has nonzero vertical derivative. The acoustic field is analytic outside the native disk, so that real zero set is an analytic graph near the contact by the implicit function theorem. The local wall coincides with this graph. Differentiating \(U(x,f(x))=0\) three times at the point gives
\[
 U_{\tau\tau\tau}+3kU_{\tau y}+f'''U_y=0.
\]
Because \(f'''\) is real, the two complex numbers \(U_y\) and \(U_{\tau\tau\tau}+3kU_{\tau y}\) have a common annihilating real quadrature. This conclusion also holds at \(U_y=0\), by choosing a quadrature that annihilates the second number. For \(\rho=-k/(1+s^2-k)\), the two extra real readings are therefore
\[
 \operatorname{Re}(e^{-i\phi}U_y)=0,\qquad
 \operatorname{Re}\!\left(e^{-i\phi}
  [(1-\rho)U_{\tau\tau\tau}-3\rho(1+s^2)U_{\tau y}]\right)=0
\]
for a common \(\phi\in[0,\pi]\). This remains a necessary condition at the limiting normalized curvature. The common phase eliminates the unknown third derivative of the wall.

## Finite jets, tails and phase coverage

For \(Z_n=H_n^{(1)}(r)e^{in\theta}\), a directional derivative along \((u,v)\) replaces \(Z_n\) by \(-(u-iv)Z_{n+1}/2+(u+iv)Z_{n-1}/2\). Iterating gives the required signed-order derivatives, and pairing the orders \(n\) and \(-n\) gives cosine and sine coefficients. The interval enclosure covers the whole Cartesian box. It uses the monotone Hankel magnitude bound at its radial lower endpoint and the exact quadratic height and slope ranges of its panel.

A derivative of order \(d\) of a signed mode has magnitude bounded by the product of its direction lengths times \(\lvert H_{n+d}^{(1)}(r)\rvert\). At \(n>24\) and \(j\leq2\), the Hankel recurrence, monotonicity in order and \(r>1\) give \(\lvert H_{n+j+1}\rvert/\lvert H_{n+j}\rvert\leq 3(1+n/r)\). Thus the tail from the third derivative uses the sixth angular moment of the exact 162 geometric majorant. The verifier computes the sums \(\sum_{\ell\ge1}\ell^p z^\ell\) through \(p=6\) by the Stirling-number formula for falling factorials.

The seven complex rows underlying the phase test are \(U,U_\tau,U_{\tau\tau},U_v,U_y,U_{\tau\tau\tau},3(1+s^2)U_{\tau y}\), where \(v=(-s,1)\). At the center of each parameter box, the finite nominal Gram matrix selects a real dual on the six second-order real readings and the two extra real readings. Fix that dual throughout the box. Its coefficients on the seven complex rows are affine in each of \(\rho,\cos\phi,\sin\phi\) separately. For any fixed projective monopole and fixed multiplier row, the quadratic lower certificate is concave in the pulled-back dual coefficients. The finite square and the squared tail norm enter with negative signs. Therefore a strict common lower certificate at all eight vertices of the rectangular range extends throughout that range. The projective search requires the same multiplier on all eight vertices for each accepted projective subregion.

The lower curvature bound is \(14945/65536\). The third-order test covers up to \(5/16\) in 155 parameter leaves and 3,982 projective nodes. The second-order test covers \([5/16,1]\) in four curvature leaves and 173 projective nodes. The phase and curvature endpoint ranges, the spatial interval, and the monopole projective cover all use outward arithmetic. A nominal search alone can miss a narrow adverse phase. At a different site, \(x=17/8\) on the curvature floor, a sixteen-angle sampling with zero lift returned 0.142, while optimizing the phase and monopole continuously gave approximately −0.0963.

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/284-lowered-walls.py --jobs 12
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/284-third-jet.py --jobs 12
```
