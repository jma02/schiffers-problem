# Constant lift needed by an unsigned rear contact at 2.235 and 2.24

Let \(Y\) be the fitted 237 upper graph, \(Q\) the original polygon used in 245, and \(I=[-321/128,-5/2]\). This is the union of parts 27 through 31 of rear panel 20. Write the point as \((x,Y(x)+1/16+e)\) and use the graph tangent \(\tau=(1,Y')\) and outer normal \(v=(-Y',1)\). On this panel the supporting-contact equations are
\[
 U=U_\tau=0,\qquad (1-\rho)U_{\tau\tau}-\rho U_v=0,\qquad
 \frac{-Y''}{1+(Y')^2-Y''}\le\rho\le1.
\]
The left panel curvature is used at the right endpoint. Incidence is \(e^{ix}\). The unsigned tests use the full physical complex monopole and all positive angular orders. [Graph and geometry](245-translated-enclosure.md) · [Previous rear certificate at 2.23](247-rear-guard.md)

For a fixed native radius \(a\), let \(e_*(a)\) be the infimum of the cutoffs \(E\) for which every such point in \(Q\) with \(x\in I\) and \(e\ge E\), at every admissible curvature, admits a normalized native phase-energy row with a positive definite completed monopole matrix. The row and its real-affine wall multipliers may depend on the point and curvature. The following are rigorous bounds.

| Native radius | Lower bound on \(e_*\) | Certified upper bound on \(e_*\) | Numerical crossing at the left-hand knot limit |
|---|---:|---:|---:|
| \(447/200=2.235\) | \(27/1024=0.0263671875\) | \(7/256=0.02734375\) | \(0.02665\) |
| \(56/25=2.24\) | \(5/64=0.078125\) | \(41/512=0.080078125\) | \(0.07878\) |

The bracket widths are \(1/1024\) and \(1/512\), respectively. The upper cutoffs certify the physical exclusion on the entire five-piece interval inside \(Q\). Use of this result in a complete enclosure requires independent guards for the other abscissas and the exterior of \(Q\). The last column records an order-24 floating-point optimization of the smallest eigenvalue over the optical multiplier, phase and phase anisotropy, followed by minimization over curvature at \(x=-5/2\). The reported crossing is measured relative to the existing \(1/16\) shift.

## Upper bounds on the complete local strip

Concavity bounds \(Y\) below by the minimum of its two endpoint values. The maximum of a single linear upper cap of \(Q\) over \(I\) occurs at an endpoint. Combining these bounds and rounding upward gives \(Y(x)+45/256\) as a valid upper guard throughout \(I\). The lowest tested tangent strictly separates the native disk by an exact rational squared-distance comparison. The verifier covers the resulting closed Cartesian rectangle in \((x,y-Y(x))\).

The proof specializes the two-contact interpolation in 244 by giving its second site's entire multiplier matrix the value zero. At a spatial and curvature midpoint a six-real-row Gram solve proposes three complex readout multipliers for each real homogeneous monopole coordinate. For each proposed energy row the interval verifier takes the four spatial vertices of the rectangle, inflates each by the second derivative interpolation errors, and tests strict positivity at both curvature endpoints with the same multipliers. For each fixed monopole the signed completed form is concave in the primitive spatial jets and separately in the curvature transfer. The full convex combinations of the certified endpoints therefore retain strict positivity. The trace energy and omitted Hankel orders are enclosed by the positive-order inverse and fourth-moment bounds of 208. The verifier retains orders through 32. The Hankel recurrence, native Bessel enclosures and geometric tail bounds use that same order. The largest dense product has 128 terms, so the inherited \(2^{-40}\) rounding allowance exceeds the binary64 accumulation bound. The verification needs 49 spatial rectangles and 1,433 accepted curvature intervals at 2.235, and 36 rectangles and 912 curvature intervals at 2.24. [Cartesian verifier](251-cartesian-lift.py) · [Integer row parameters](251-cartesian-rows.json) · [Interpolation and tail proof](244-paired-graph.md)

## Obstructions to an individual quadratic comparison

Let \(O\) denote the optical equality and \(Q_b,C_b\) the isotropic and anisotropic native moments. For the listed points construct finite cosine and sine columns \(m,g\) from fixed dyadics by solving for the monopole and both first dipoles. The complex \(3\)-by-\(3\) system has nonzero determinant by interval evaluation. Column \(m\) cancels the incident plane in all three readings and \(g\) has homogeneous readings. The two equally weighted atoms \(m\pm t g\) satisfy all three contact equations exactly, and
\[
 t^2=\frac{-O(m)}{\sum_j w_j |g_j|^2}>0,
 \qquad w_0=1,\quad w_j=2\text{ for positive angular order},
\]
forces \(\mathbb E O=0\). For any normalized row, with arbitrary optical multiplier and phase anisotropy of modulus at most one, its mean is at most \(\mathbb E Q_b+|\mathbb E C_b|\). Adding affine wall multipliers preserves each atom's energy, and completing the positive orders gives a lower form \(H\). The second moment of the unshifted homogeneous monopole \((1,\Re b_0,\Im b_0)\) has trace \(1+|m_0|^2+t^2|g_0|^2\) and rank two. Consequently
\[
 \lambda_{\min}(H)\le
 \frac{\mathbb E Q_b+|\mathbb E C_b|}{1+|m_0|^2+t^2|g_0|^2}.
\]

| \(a\) | \(x\) | Extra lift \(e\) | \(\rho\) | Upper bound for every \(\lambda_{\min}(H)\) |
|---|---:|---:|---:|---:|
| 2.235 | \(-5/2\) | 0 | \(17/128\) | \(-0.07607\) |
| 2.235 | \(-5/2\) | \(27/1024\) | \(33/256\) | \(-0.0007882\) |
| 2.24 | \(-5/2\) | 0 | \(17/128\) | \(-0.22886\) |
| 2.24 | \(-5/2\) | \(5/64\) | \(31/256\) | \(-0.0018174\) |

All four locations lie strictly below the upper caps and the chosen curvatures lie strictly above the left panel's lower bound. The determinant and strict inequalities persist for \(x<-5/2\) sufficiently close to the knot and for small changes of lift, with the three solved coefficients adjusted continuously. The same higher-lift witnesses also obstruct any smaller strip cutoff. The two-atom average tests the single-row relaxation. A projective family can use different rows for different physical monopoles. [Moment verifier](251-rear-moment.py) · [Rational coefficient data](251-moment-data.json) · [Projective comparison](230-projective-monopole.md)

Two specific compact curvature modifications also fail this unsigned test at 2.235. Take a symmetric \(C^1\) bump centered at \(-101/40\), with \(b''=-C\) on the central half-width \(u=1/40\) and \(b''=Cu/v\) on the shoulders of length \(v\), vanishing past both shoulders. For \((C,v)=(1/4,1/40)\) the point at \(x=-199/80\) on the bumped guard with \(\rho=1/8\) gives \(\lambda_{\min}(H)<-0.05155\). For \((C,v)=(3/10,1/8)\) the point at \(x=-12/5\), \(\rho=23/128\) gives \(\lambda_{\min}(H)<-0.05885\). The unmodified graph at \(x=-19/8\), \(\rho=53/256\) also gives \(\lambda_{\min}(H)<-0.004397\). These three tests are at zero extra lift relative to the corresponding bumped or unmodified guard.

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/251-rear-moment.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/251-cartesian-lift.py --radius 447/200 --extra 7/256
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/251-cartesian-lift.py --radius 56/25 --extra 41/512
```
