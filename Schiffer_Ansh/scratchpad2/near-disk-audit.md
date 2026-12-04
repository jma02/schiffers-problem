# Independent audit and a common frequency band for the near-disk class

**Result.** At every \(k\) in the closed interval
\[
       6.449999\ \le k\le\ 6.450001,
\]
each fixed incident traveling plane wave identifies every planar sound-soft radial \(C^2\) obstacle with \(1\le\rho\le1+2\epsilon,\ |\rho'|\le3\epsilon,\ \epsilon=10^{-10}\), against every admissible rival. The interval is the same for all graphs and all incident directions. Throughout the interval \(\lambda_8(D)<k^2<\lambda_9(D)\). This includes the analytic asymmetric example from the [fourteen-sign proof](winding-example.md).

## Experiment 1. Audit the geometric and numerical arguments at the center frequency

I independently reran the [fourteen-sign verifier](winding_example_check.py) and the [exterior verifier](near_disk_exterior_check.py) at \(k_*=129/20\) with python-flint 0.9.0. The latter closed 3,593 dyadic angular intervals, with maximum bisection depth 12, and all 1,024 transverse-ray intervals. The bound on disk scattering for \(r\ge54/5\) was below \(0.928151\). On every compact angular and transverse interval the midpoint minus the derivative allowance bounds the finite sum throughout that interval. The omitted tail is subtracted separately, once. The far-region estimate follows from the monotone decrease of each fixed-order Hankel modulus with radius. The ray is perpendicular to the incident direction, so its plane-wave term is constantly one and all odd angular factors vanish.

On the true wall \(\Gamma\) the outgoing correction \(w=U_D-U_0\) has \(\|w\|_\infty\le1600\epsilon\) and \(\|\partial_\nu w\|_2<500000\epsilon\). The exterior Green representation uses the single-layer kernel \(iH_0^{(1)}(k|x-y|)/4\) and its source-normal derivative, of modulus at most \(k|H_1^{(1)}(k|x-y|)|/4\). For \(|x|\ge6/5\), the distance satisfies \(k|x-y|\ge k(6/5-1-2\epsilon)>1\). The verifier proves \(|H_0^{(1)}(1)|,|H_1^{(1)}(1)|<1\). Cauchy–Schwarz on the single layer, the length \(|\Gamma|<7\) on the double layer, and Hankel monotonicity give the following global bound:
\[
      |w(x)|\le \tfrac14\big(\sqrt7\cdot500000+7k\cdot1600\big)\epsilon .
\]
At \(k_*\) the right side is below \(3.487790\cdot10^{-5}\). Both terms are needed. The estimate holds uniformly in the allowed shape and orientation.

The circles and the transverse segment form a connected nonzero set with the entire far region, disjoint from \(D\). They all lie in the unbounded common exterior \(G\) for any equal-data rival: a continuous path in this set from infinity to a first point on the rival would force the known total field to vanish there. Every outward-protruding rival has a material point in \(E_D\setminus\overline G\), by regular openness. Its component there avoids every barrier circle. It lies in a single annulus of width at most \(2/5\) and inner radius at least 1. This argument includes a joint exterior with bounded pockets, and the rival can have several components.

The known field vanishes on the whole boundary of this discrepancy component by the true wall trace and continuation from \(G\). Value truncations put its nontrivial real component in \(H^1_0\); extension by zero works even if the two walls touch. Conjugating the radial derivative by \(\sqrt r\) and applying interval Dirichlet Poincaré gives a lower bound \((5\pi/2)^2-1/4>61\) for its Rayleigh quotient, which contradicts \(k_*^2\). If instead a smaller rival touches the connected true boundary, the planar tangent-contact lemma propagates the common component around the entire outer wall. Connected exterior precludes an empty cavity inside that wall. A strictly buried rival supplies the connected shell and two independent quadratures in the [fourteen-sign argument](winding-test.md). The fourteen alternating boundary signs force eight sign domains there. Their total area already contradicts \(|D|\le\pi(1+2\epsilon)^2\) by Faber–Krahn. This area route suffices without choosing an eigenbasis at a multiple eigenvalue.

**What worked.** The nonzero margin exceeds the *pointwise* Green error on the entire connecting path, so the circles are accessible from infinity for the physical obstacle. Treating only a single connected rival or assuming its exterior intersection is connected would leave configurations uncovered.

## Experiment 2. Certify all frequencies in a common closed interval

The [band verifier](near_disk_frequency_band_check.py) first runs the exact center-frequency exterior checks. It splits \([k_*-10^{-6},k_*+10^{-6}]\) into sixteen closed subintervals, enclosing both exact endpoints of each with Arb. On each entire box it runs the winding verifier. All eight half-circle signs, all Bessel tests, both spectral bounds, and \(|H_1^{(1)}(k)|<2|H_0^{(1)}(k)|\) pass on every box. The disk's fixed sign arcs rotate with the illumination; the physical graph need not be symmetric. The uniform wall bounds in the [fourteen-sign calculation](winding-example.md) remain valid on the band: \(6<k<7,\ k/2<3.5\) give the five bounds \(69,800,3000,1200,6000\) there, and the farthest coefficient in its multiplier estimate is \(2(1/2+2k)/(1/2)<58\).

Here is the frequency derivative estimate used to transfer the exterior barriers. Write \(H_n=H_n^{(1)}\), \(e_0=1,\ e_n=2\) for \(n\ge1\), and
\[
       a_n(k,r)=e_n i^n J_n(k)\frac{H_n(kr)}{H_n(k)},\qquad
       A_n=\frac{(7/2)^n}{n!}.
\]
On \(1\le r\le11\) and on the frequency band, \(|J_n(k)|\le A_n\). For \(n\ge1\) use \(H_n'=H_{n-1}-nH_n/x\), \(|H_{n-1}(x)|\le|H_n(x)|\), \(|H_n(kr)|\le|H_n(k)|\), and \(J_n'=nJ_n/x-J_{n+1}\). Differentiating all three factors gives
\[
       |\partial_k a_n(k,r)|
       \le2\big[A_{n+1}+(r+1+3n/k)A_n\big].
\]
For \(n=0\), \(J_0'=-J_1,\ H_0'=-H_1\). The checked ratio \(|H_1(k)|/|H_0(k)|<2\), monotonicity \(|H_1(kr)|\le |H_1(k)|\), and \(|J_0(k)|,|J_1(k)|\le1\) give \(|\partial_k a_0|\le1+2(r+1)\). The last bounds on \(J_n\) also follow from the integer-order cosine integral. [Bessel integral and derivative formulas](https://dlmf.nist.gov/10.9) · [Recurrences](https://dlmf.nist.gov/10.6) · [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

The uniform majorants permit termwise differentiation. Including the incident term, the sum is bounded above by
\[
       11+(1+2\cdot12)+2e^{7/2}\big(13+3(7/2)/6\big)<1100 .
\]
Therefore the change in the complex disk field on every certified circle and the transverse segment is at most \(1100|k-k_*|\). For the far region, apply the same summed derivative estimate **at \(R=54/5\)** to \(\sum_n|a_n(k,R)|\) using the reverse triangle inequality; monotonicity in \(r\) then propagates the new upper bound outward at each fixed \(k\). This avoids differentiating a plane wave at unbounded radius.

The bound \(|w|<0.00004\) above holds throughout the band. Subtracting both errors from the center bounds gives \(|U_D|>0.00085\) on all 25 circles and \(>0.0988\) on the transverse segment. Adding both errors to the verified center upper bound \(0.96\) gives \(|U_D^s|<0.962\) for every \(r\ge R\). The radial Rayleigh inequality still exceeds \(k^2\). This proves the uniform closed-band result.

To reproduce all checks with python-flint installed, run:

~~~text
python near_disk_frequency_band_check.py
~~~

**What worked.** Frequency differentiation is needed only on the compact annulus and for the coefficients on its outer circle. Sixteen short frequency boxes suffice for the small-argument conormal calculation.

**What failed.** Directly widening the Bessel arguments throughout the exterior checker failed even for a radius of \(10^{-20}\) in \(k\), owing to interval overestimation at the largest arguments. This does not indicate physical zeros there. The analytic majorant controls the entire frequency interval at once. The certified band gives a sufficient width; its endpoints have no asserted optimality.
