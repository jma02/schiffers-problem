# Directional Hankel tails on the 2.30 comparison

At native radius \(a=23/10\), every supporting contact above the 296 comparison graph inside \(W=(69/64)Q\) is excluded on panel 31, \(-11/8\le x\le-5/4\). The proof covers the exact graph, every vertical offset up to the polygon ceiling, every admissible supporting curvature and the full projective monopole. Its eight closed eighths use 340 accepted spatial rectangles, 2,381 curvature leaves and 911,072 projective chart nodes. It uses the frozen 296 center multipliers. [Verifier](301-forward-tail.py) · [Per-piece records](301-forward-tail.tsv) · [Comparison curve](296-fitted-curve.py)

## Signed angular orders and directional derivatives

Let \(M_n(r)=|H_n^{(1)}(r)|\) and \(Z_n=H_n^{(1)}(r)e^{in\theta}\). Choose a lower radial bound \(2<R\le r\). For \(n\ge 25\), Nicholson's integral gives \(M_{n-1}\le M_n\) and \(M_n(r)\le M_n(R)\). The three-term recurrence gives \(M_{n+1}(r)\le(1+2n/R)M_n(r)\). For a constant direction \(d=(u,v)\) of length \(L\), the Cartesian derivative is

\[
D_dZ_n=-\tfrac12(u-iv)Z_{n+1}+\tfrac12(u+iv)Z_{n-1}.
\]

Each coefficient has modulus \(L/2\). Thus \(|D_dZ_n|\le L(1+n/R)M_n(R)\). Applying the ladder twice bounds \(|D_d^2Z_n|\) by \(L^2(M_{n-2}+2M_n+M_{n+2})/4\), with the moduli evaluated at \(r\). In units of \(L^2M_n(R)\), this is at most

\[
b_2=\frac{3+(1+2n/R)(1+2(n+1)/R)}4.
\]

The desired loss of two angular powers follows from the exact nonnegative difference

\[
2R^2\big[(1+n/R)^2-b_2\big]=(2n-1)(R-2)+2(n-1).
\]

These bounds hold for the opposite signed order by \(H_{-n}^{(1)}=(-1)^nH_n^{(1)}\), since the two shifted moduli exchange roles. For any one of the derivatives, write \(A=DZ_n\) and \(B=(-1)^nDZ_{-n}\). The cosine and sine jets are \(C=(A+B)/2\) and \(S=(A-B)/(2i)\). Hence \(|C|^2+|S|^2=(|A|^2+|B|^2)/2\). The factor two in the positive-order cosine/sine energy matches the two signed orders in the tail sum. [Signed angular ladder](284-third-jet.md) · [Native tail bound](162-trace.py)

## Applying the four moments

On each spatial rectangle, take \(R\) as the outward lower bound for the radial distance rounded down to the next \(1/64\). Concavity bounds its vertical coordinate below by the smaller endpoint height plus the minimum offset, and above by the midpoint tangent plus the maximum offset. Let \(L\) bound \(\sqrt{1+(Y')^2}\) from above at the two endpoints. For \(p=0,2,4\), the table \(T_{2,p}\) bounds \(\sum_{|n|>24}q_n M_{|n|}(R)^2(1+|n|/R)^p\). The four primitive readings \(U,U_\tau,U_{\tau\tau},U_v\) have respective weighted tail norms bounded by

\[
\sqrt{T_{2,0}},\qquad L\sqrt{T_{2,2}},\qquad L^2\sqrt{T_{2,4}},\qquad L\sqrt{T_{2,2}}.
\]

The triangle inequality combines these four bounds with the four complex dual coefficients. The affine driving column uses its existing \(\sqrt{T_{0,0}}\) bound. Cauchy–Schwarz on the three real homogeneous coordinates gives the diagonal tail subtraction in 250. One fixed dual at both curvature endpoints proves the interior by concavity. The sum of absolute values is nonnegative and convex in the dual, so its square enters with a negative sign. [Moment construction](172-jet-cert.py) · [Outward projective test](250-forward-projective.py)

The audit independently reconstructs the geometric moments using finite differences of the polynomial in the angular order and rational geometric sums. It checks the stored outward bounds and their square roots against these rational values and checks the polynomial identity for the second directional derivative. Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/301-forward-tail.py --audit
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/301-forward-tail.py --jobs 8
```
