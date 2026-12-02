# One prescribed plane wave identifies a planar sound-soft obstacle through \(kR=2.285\)

Suppose a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary lies in some closed disk of radius \(R\) with \(kR\le457/200\). Its exact complex far field in every observation direction, for any one prescribed incident plane wave at wavenumber \(k\), identifies it among all obstacles in that class. The disk center can be unknown. Rivals can have any size, and all obstacles may have several material components. [Corollary 8 and Figure 14](../../finite_list_short.pdf#page=20)

## Proof

Scale lengths by \(k\), center the disk at zero and take the incident wave to be \(e^{ix}\). The preliminary comparison through \(2.30\) places each rival in the fixed polygon \(W=(69/64)Q\). The axial inequalities through \(2.29\) place its closure in the open slab
\[
              -37635/8192<x<49295/8192.
\]
Both conclusions apply at \(457/200\) by disk inclusion. [Preliminary enclosure](276-envelope.md) · [Axial bounds](278-axial-caps.md)

At \(2.2825\) it sufficed to raise the whole upper comparison wall by \(1/128\). At \(2.285\) we use the available space differently. Starting from the joined \(2.28\) upper curve on the longer slab, lower it by as much as \(0.03364\) near \(x=-1.49\) and raise it by as much as \(0.03062\) near \(x=2.07\). The correction has zero initial height and slope and 33 rational second derivatives. The resulting upper wall \(T\) is concave, has matching one-sided slopes and puts the full disk behind every tangent. The enclosed region lies below the upper tangents at the knots and at the auxiliary eighth-grid nodes. Reflect those tangents in the incident axis and intersect with the slab and \(W\) to obtain the fixed spectral polygon \(P\). [Previous uniformly raised wall](283-native-radius.md) · [Exact curve and spectral polygon](285-fitted-curve.md)

If a rival reaches the upper curve, maximize \(e=y-T(x)\) on its closure. The axial bounds put this maximum inside the slab. For \(e\ge0\) the tangent to \(T+e\) at the contact supports the rival and separates it from the native disk. Equality of the total fields from the exterior forces the analytic native pressure to vanish along the rival wall there. Its value, first tangential derivative and a curvature-dependent combination of its second tangential derivative and first normal derivative must vanish. At a regular point the wall must bend inward at least as fast as the touching curve. The allowed curvature parameter also includes the singular case. All of the resulting energy inequalities must hold for a single complex angular mean. The interval calculations exclude that possibility throughout \(W\) above the curve, on both sides of every curvature knot. They enclose the contribution of every omitted angular order. Reflection of the experiment gives the lower comparison. [Wall equations](216-curved-graph.md) · [Common angular-mean test](254-rear-projective.md)

The physical replay covers all 105 panels from the left endpoint to the right endpoint in 135 closed pieces. Its audit reconstructs their exact abscissas and vertical offset bounds from \(W\). Across accepted pieces it records 19,620 spatial cells, 128,352 curvature intervals and 26,822,588 projective nodes. For the early rear panels it uses the existing rear multiplier rows with the new radius and graph. The smaller proposed row banks initially left two early panels unresolved. Both close with the released rear rows. [Wall verifier](285-fitted-walls.py) · [Per-piece replay](285-fitted-replay.tsv)

The true disk and every rival now lie in \(P\), which has at most two even Dirichlet modes and zero odd modes through one on the scaled coordinates. The rational square-average spectral check uses 30,315 upper-half cells. Two distinct matching obstacles would produce a bounded discrepancy chamber with two independent real pressure components at eigenvalue one and a strictly lower ground state. Their zero extensions would give a three-dimensional space in \(P\) with Rayleigh quotient at most one. This contradiction proves uniqueness, including equality in the radius bound. [Spectral verifier](285-fitted-curve.py) · [Three-mode chamber argument](../../finite_list_short.pdf#page=21)

The largest admitted disk has diameter \(2.285/\pi\approx0.727\) wavelengths. The list has at most two members through \(kR=2.367\). At arbitrary size the general conclusion remains finiteness. [Two-member bound](231-list-two.md)

There is also a ceiling on this way of increasing the radius. Write \(j_{\nu,1}\) for the first positive zero of \(J_\nu\). The native disk of scaled radius \(A=kR\) already has a radial ground state at \(j_{0,1}^2/A^2\) and two independent angular modes at \(j_{1,1}^2/A^2\), with angular factors \(\cos\theta\) and \(\sin\theta\). When \(A\ge j_{1,1}\approx3.8317\), these three functions all have Rayleigh quotient at most one on their span. Extending them by zero into any enclosure of the disk gives the same three-dimensional trial space there. Thus any proof at that size using the same chamber must exploit more information than the total number of modes in an enclosure containing the entire native disk. [Circular membrane eigenfunctions, Lecture 14](https://www.math.hmc.edu/~ajb/PCMI/lecture14.pdf) · [Bessel zeros](https://dlmf.nist.gov/10.21)

## Replay

Run from the repository root.

~~~sh
check() {
  script=$1
  shift
  OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt \
    python -IB "scratchpad/unconditional-round/$script.py" "$@"
}
check 276-envelope --radius 23/10 --jobs 12
check 278-axial-caps --audit
check 278-axial-caps --jobs 12
check 285-fitted-curve
check 285-fitted-walls --audit
check 285-fitted-walls --jobs 12
~~~
