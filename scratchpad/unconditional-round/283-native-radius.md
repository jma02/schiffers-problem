# One prescribed plane wave identifies a planar sound-soft obstacle through \(kR=2.2825\)

Let a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls fit in a closed disk of radius \(R\). If \(kR\le913/400\), its full complex far field at wavenumber \(k\) for one prescribed incident plane wave determines the obstacle uniquely among all obstacles of this class. The disk center can be unknown, and both the true obstacle and a rival may have several material components. A rival has unrestricted size and location.

Scale lengths by \(k\), center the native disk at the origin, and align the incident direction with increasing \(x\). The radius-2.30 preliminary comparison puts every rival strictly inside \(W=(69/64)Q\). The radius-2.29 axial comparison then gives the strict slab
\[
          -37635/8192<x<49295/8192.
\]
Both bounds apply by disk inclusion. The forward cap is \(x_R+5/16\), with \(x_R=46735/8192\). [Preliminary polygon](276-envelope.md) · [Axial supports](278-axial-caps.md)

Let \(Z\) be the concave curve obtained by joining the 280 rear and 279 forward comparisons at \(x=1/2\). For this radius compare the upper wall with \(G(x)=Z(x)+1/128\). Raising the curve preserves its tangent direction and one-sided curvature and moves its contact tests to different points of the native field. All phase energies and infinite angular tails in the contact calculation use native radius \(913/400\). [Rear curve](280-rear-curve.md) · [Forward curve](279-forward-curve.md) · [Lifted contact evaluation](283-lifted-walls.py)

If a rival meets or crosses \(G\), take a maximizer of \(y-G(x)\) on the rival. Concavity gives a global supporting line there. The smallest certified whole-piece lower bound on the distance from the origin to such a supporting line exceeds 3.3487, so the line strictly separates the native disk from the exposed half-plane. The native field therefore vanishes on the exposed rival wall near the contact. Its pressure, tangential derivative and the curvature-dependent second-order condition must hold together. On each closed panel the verifier excludes the full admissible offset, curvature and complex monopole ranges using outward intervals, all retained angular coefficients through order 24, and their infinite tails. The one-sided curvature at a spline knot suffices from either incident panel. Reflection about the incident axis applies the same exclusion below the lower curve \(-G\). [Wall conditions](216-curved-graph.md) · [Common-monopole interval test](254-rear-projective.md)

The two axial lines, the faces of \(W\), and the tangents to \(G\) and their reflections define a single polygon containing the native disk and every matching rival. At mesh \(1/32\), a direct rational cut-cell count on 30,362 upper cells gives at most two even Dirichlet eigenvalues and zero odd eigenvalues through one. Two distinct matching obstacles would give a bounded discrepancy chamber inside the polygon. Its two independent real pressure components at eigenvalue one, together with a ground state below one, extend by zero to a three-dimensional trial space with Rayleigh quotient at most one. This contradicts the polygon's count. Smaller native radii qualify in the same closed reporting disk. [Exact spectral calculation](283-native-radius.py) · [Chamber argument](../../finite_list_short.pdf) · [Earlier 2.28 comparison](282-native-radius.md)

## Replay

The 52 rear panels are covered by 88 pieces. The 53 forward panels need 57 pieces, including two halves of panel 103 and four quarters of panel 104. The last quarter ends exactly at \(49295/8192\). The audit reconstructs each abscissa interval and rounded upper offset from the fixed polygon and the lifted graph, checks whole-panel tangent separation, and verifies that the 145 closed pieces meet without gaps. [Complete record](283-native-replay.tsv)

| Portion | Closed pieces | Terminal spatial cells | Curvature intervals | Projective nodes |
|---|---:|---:|---:|---:|
| Rear | 88 | 6,839 | 34,222 | 8,948,492 |
| Forward | 57 | 11,042 | 80,400 | 14,195,674 |
| Total | 145 | 17,881 | 114,622 | 23,144,166 |

The projective counts refer to accepted spatial cells. One packaged replay of forward panel 53 reproduced the stored nine fields exactly.

Run from the repository root.

~~~sh
check() {
  script=$1
  shift
  OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
    python -IB "scratchpad/unconditional-round/$script.py" "$@"
}
check 276-envelope --radius 23/10 --jobs 12
check 278-axial-caps --radius 229/100 --jobs 12
check 283-native-radius --audit
check 283-native-radius --spectrum
check 283-native-radius --jobs 12
~~~
