# A single plane wave identifies planar sound-soft obstacles through \(kR=1.97\)

Suppose an admissible sound-soft obstacle with connected exterior in the plane fits inside a closed disk of radius \(197/(100k)\). At any fixed incident direction, its full complex far field identifies it among all admissible obstacles. The rival may have several components and its size and location are unrestricted. The class here has one-sided \(C^{1,\mathrm{Dini}}\) walls, including at support points. This extends the [radius-1.90 theorem](165-wall-support.md) by changing the support polygon and certifying its spectrum on a finer mesh.

Translate the enclosing disk to the origin, scale to \(k=1\), and rotate the incident direction to the positive horizontal axis. The [interval verifier](170-wall-support.py) proves that every matching obstacle satisfies the five strict inequalities
\[
 -\tfrac34x+|y|<\tfrac{63}{16},\qquad
 -\tfrac12x+|y|<\tfrac{13}4,\qquad
 -\tfrac14x+|y|<\tfrac{201}{64},\qquad
 \tfrac{15}{32}x+|y|<\tfrac{319}{64},\qquad
 -\tfrac58 x+|y|<\tfrac{225}{64}.
\]
In each exterior half-plane a matching wall would attain its outermost point in common accessible fluid closure. The continued native total and its first derivative parallel to the supporting line would both vanish there. The certificate excludes this simultaneous zero throughout each half-plane using the pressure and derivative from the same disk trace inequality. Reflection in the incident axis gives the five opposite inequalities. The outer amplitude bound for \(r\ge32\) is less than \(89176/100000\).

The filled disk still has positive Dirichlet Helmholtz energy on functions of zero rim trace. For \(0\le s\le2\), set \(z=s^2/4\le1\). The alternating Bessel series gives \(J_0(s)\ge1-z+z^2/4-z^3/36>0\). The [rational trace computation](162-trace.py) verifies all other retained positive weights and the entire tails. It uses the same nine trial multipliers as at 1.90 and keeps orders through 16. Between radii \(5/2\) and 4 the certificate uses a separate rational upper tail bound at each multiple of \(1/8\). Each box uses the bound for the greatest available radius below or equal to its lower endpoint, valid by monotonicity. The five upper half-planes clear after respectively 7, 7, 7, 10 and 7 dyadic subdivisions. All coordinate coefficients are exactly representable binary rationals. A limit of strictly interior obstacles by dilation gives the closed-disk assertion, as in the [support proof](165-wall-support.md).

The [integer spectral checker](163-grid.py) covers the polygon by 17,466 square cells of width \(1/16\). Its verified matrix factorization gives at most two Dirichlet eigenvalues at or below 1. A nonempty disagreement inside the polygon supplies two independent Dirichlet eigenfunctions at 1 and a positive ground state strictly below 1. Zero extension to the polygon contradicts the count. This argument uses the original measured traveling wave on both candidates. The [exterior and spectral estimates](165-wall-support.md) justify the tests, including irregular seams of the disagreement.

Run the full certificate from the repository root with

```sh
uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/170-wall-support.py
```

The assumptions still restrict the size of one candidate. At arbitrary prescribed wavelength the existence of two candidates with the same traveling-wave data remains unresolved.
