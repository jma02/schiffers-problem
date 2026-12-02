# Choosing the comparison translate from the measured far field

Set the wavenumber to one, put the native disk at the origin, and take the incident direction to be positive horizontal. Let \(Y\) be the physical spline at 2.225 and \([x_L,x_R]\) the two axial caps of its preliminary polygon \(Q\). Put \(d=1/16\). A single sign, computed from seven physical sine harmonics of the far field, selects one of the two graph enclosures translated vertically by \(d\) or \(-d\). The native energy in this test uses radius \(a=223/100\). [Physical spline and spectral comparison](237-native-radius.md)

Write the outgoing terms in the form
\[
 b_0 H_0(r)+\sum_{n\ge1}H_n(r)
       \big(c_n\cos n\theta+s_n\sin n\theta\big),
\]
where \(H_n=H_n^{(1)}\). The sine coefficients here equal \(\sqrt2\) times the corresponding coefficients for the orthonormal real angular basis. They are the same for all rivals matching the given far field. Define
\[
 L=2^{-16}\sum_{n=1}^7 (u_n\Re s_n+v_n\Im s_n).
\]

| Order | \(u_n\) | \(v_n\) |
| ---: | ---: | ---: |
| 1 | −1570 | 3585 |
| 2 | 667 | −5400 |
| 3 | 82654 | 134983 |
| 4 | −142212 | 82771 |
| 5 | 62638 | −3244 |
| 6 | −250265 | −272209 |
| 7 | 349877 | −3184136 |

For \(L\le0\) we exclude all upper supporting contacts in the closed strip
\[
 x_L\le x\le x_R,\qquad Y(x)-d\le y\le Y(x)+d.
\]
The preliminary physical bounds are \(x_L<x<x_R\) and \(|y|<Y(x)+d\). Under those bounds, any violation of the lowered upper support has a maximizer of \(y-Y(x)\) in this strip. Its translated tangent is strictly separated from the native disk even at the strip's lower edge. The graph is concave, so the upper half-plane beyond that tangent is in the common unbounded exterior. The local supporting-wall jet equations then hold at this extremum. Excluding every such contact places the entire rival in the region between \(-Y(x)-d\) and \(Y(x)-d\). Reflection in the incidence axis preserves the incident plane wave and changes the sign of every \(s_n\). Applying the same argument to the reflected native field and rival when \(L\ge0\) places the original rival between \(-Y(x)+d\) and \(Y(x)+d\). For \(L=0\) both bounds apply. Each choice is a vertical translate of the same region. [Supporting-contact equations](216-curved-graph.md) · [Preliminary guards and translated containment](245-translated-enclosure.py)

## The signed energy test

For each chosen native phase and optical multiplier, use its real energy inequality \(E\le0\). If \(L\le0\), then \(E+\gamma L\le0\) for any real \(\gamma\ge0\). At a supporting contact add twice a real reading of the three complex wall equations
\[
 C_\rho(U)=(U,U_\tau,(1-\rho)U_{\tau\tau}-\rho U_v)=0.
\]
Here the derivative subscript \(\tau\) denotes the tangent \((1,Y')\). The normal direction is \(v=(-Y',1)\). With the phase-rotated monopole held free, choose complex reading weights affine in its two real coordinates. The square completion in every positive-order coefficient gives a homogeneous real three-by-three form in the monopole, as in the previous free-monopole test. [Native phase and optical energy](180-quadrature-budget.md) · [Affine free-monopole form](208-conditional-monopole.md)

For clarity, write \(z_n=(\Re(e^{i\phi}s_n),\Im(e^{i\phi}s_n))\). Let \(\ell_n\) be the two real weights for which \(L=\sum\ell_n^tz_n\), and let \(W_n\) be the inverse quadratic energy block for this sine coefficient. It is \(2M_n^{-1}\) in the notation of the native energy calculation. Put
\[
 T=\sum_{n=1}^7 \ell_n^tW_n\ell_n,\qquad
 v_n=e^{-i\phi}\big((W_n\ell_n)_1+i(W_n\ell_n)_2\big).
\]
Let \(V\) be the outgoing sine field with coefficients \(v_1,\ldots,v_7\) and zero elsewhere. Use homogeneous coordinates \(m=(1,m_1,m_2)\) after the chosen monopole translation and affine weights \(q(m)=\sum_{j=0}^2m_j q_j\). The correction to the old square-completed lower bound on \(E+2\Re(q(m)^t C_\rho(U))\) is
\[
 -\gamma\Re(q(m)^t C_\rho(V))-\gamma^2 T/4 .
\]
Indeed the linear reading row \(A\) on each sine coefficient becomes \(A+\gamma\ell_n/2\), whose negative squared dual norm differs by these two terms after summation. Only the first seven sine rows change. The original rigorous lower bound on the infinite tail therefore still applies. With a fixed phase, \(\gamma\), affine reading and monopole translation, the square-completed form is concave in \(\rho\) for each fixed monopole. A positive definite form at both ends covers every intermediate curvature. The verifier includes the singular-contact endpoint \(\rho=1\).

Floating-point solves select admissible witnesses for each space-curvature box. The interval checker encloses the seven finite harmonic jets, applies both corrections, and proves positivity by enclosing the two monopole minors and the full determinant. It also uses the ordinary unconditional scalar exclusions on boxes where they suffice. The geometry masks keep every point between the two physical strip edges. There are no interior polygon restrictions. [Signed interval verifier](242-odd-sign.py) · [Per-panel choices of phase and optical weights](242-odd-rows.json)

## Replay

The full run closed all 404 subpanels of the 101-panel graph in 447,376 polar boxes, reaching spatial depth 9. Each panel has four terminal exclusions. [Complete replay counts](242-odd-replay.tsv)

Run from the repository root. The default checks all signed graph contacts. Its optional worker count parallelizes independent subpanels. The selector `--piece 44 3 4` checks the final quarter of panel 44.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/242-odd-sign.py --workers 29
```
