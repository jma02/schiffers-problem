# Near-wall fluid accessible from the radius-1.45 circle at every incidence

Let \(k=8\), \(\rho(\theta)=1+(3/25)\cos3\theta\), and \(R=29/20\). For every incident plane angle \(\delta\) there is a selection of mesh rays \(\theta_j=2\pi j/48\), with maximum consecutive angular spacing \(\pi/8\), on which the actual Dirichlet total satisfies

\[
       |U_\delta(r,\theta_j)|>0.00567\,(r-\rho(\theta_j)),
                   \qquad \rho(\theta_j)<r\le R.
\]

The intervening near-wall cells therefore have area at most \((R^2-0.88^2)\pi/16<0.260772\). This is strictly below the minimum area \(\pi j_{0,1}^2/64>\pi(2.4)^2/64\) for an open Dirichlet chamber admitting a nontrivial \(k=8\) scalar mode. If the entire radius-\(R\) circle is a nonzero ring accessible from infinity, every displayed spoke is also accessible. Any soft-rival discrepancy component on the inner side of the ring then lies in one of the cells, an impossibility by Faber–Krahn. This near-wall calculation does not assume that the whole field in the annulus is zero-free; actual charged zeros occur there at some incident directions. [Checker](trilobe-inner-spoke-network.py) · [Verified output](trilobe-inner-spoke-network.log)

Use the [fixed all-incidence bank](six-neutral-incidences-one-trilobe.md) for the trial \(T\), setting \(h=r-\rho\) and

\[
        G(\xi,\delta)=\frac{T_\delta(\rho+h,\theta_j)-T_\delta(\rho,\theta_j)}{h},
       \qquad h=(R-\rho)(1-\cos\xi)/2.
\]

At \(h=0\) use the partial radial derivative. On \(0<h\le0.1\), the [radial barrier](three-lobe-uniform-conormal.md) gives \(|U/h-G|\le A<0.000462\). For \(h\ge0.1\), every wall point is at distance at least \(0.1/1.10\). Indeed a shorter segment to a nearest point would stay above the inner bounding radius and the bound on \(|\nabla(r-\rho)|\) would force \(h<0.1\). Thus the same Green bound \(M_{0.1}\) used on the outer face of the collar applies at every such point. Since \(M_{0.1}+F_0\le0.05 A\), subtracting the trial wall value and dividing by \(h\) costs at most \(A/2\) there.

For fixed \(\theta_j\), sample \(\xi\) at \(0,\pi/300,\ldots,\pi\), and \(\delta\) at all 1320 distinct steps of \(\pi/660\). The trial quotient is holomorphic as a function of either variable on its strip, including at \(h=0\), by its integral as an average radial derivative. On the pure \(|\Im\xi|\le1\) strip the Hankel arguments in this integral have real part at least \(8[0.88-(R-0.88)(\cosh1-1)/2]\) and imaginary part of modulus at most \(4(R-0.88)\sinh1\). The same order-zero/one Schläfli bounds and upward absolute order recurrence as in the all-incidence bank therefore bound the tail in \(\xi\). On the real domain the only incident-direction tail above order 38 comes from the incident plane; bound its averaged radial derivative there by Sonine and the adjacent-order derivative recurrence, now with Bessel argument at most \(8R\). With the two cutoffs \(96,38\) the rectangular Fourier truncation differs from \(G\) by less than \(4.08\times10^{-13}\).

The checker evaluates each outgoing quotient through the ordinary complex difference (or the derivative at the zero step) in Arb. It uses the actual wall angle, including all cosine and sine modes. Finite matrices in complex ball arithmetic combine these with the exact outgoing weights before the established \(2^{-27}\) quantization of each incidence harmonic. When an upward recurrence encloses a high-order incident \(J_m\) too loosely, it reevaluates that regular Bessel coefficient directly in Arb. All incidence dot products are exact integers with checked signed-64-bit bounds. The real and imaginary errors at each node are bounded by \(281/2^{27}\), as in the full conormal calculation. The absolute centered differences including these errors, divided by squared steps, are bounded by 60 in \(\xi\) and 1200 in \(\delta\). Applying the tensor Bernstein difference estimate gives trial bilinear interpolation error below \(0.004968\).

A ray is certified for an entire closed incident-angle cell if for every radial cell the four corners share a subunit component or diagonal projection above \(1/90\), before the two quantization errors are deducted. Subtracting those errors, the interpolation allowance and the physical comparison gives the stated \(0.00567\) lower bound. On the nine template rays \(j=0,\ldots,8\), the first seven cover all 1320 incidence cells, and the last two cover 1283 and 1294 cells. These counts need not by themselves ensure coverage. The checker retains the actual cell indices. Simultaneous threefold rotation and reflection of the **physical** problem recover the appropriate certified lists at all 48 physical rays. A negative reflection sends an incidence interval index \(i\) to \(-i-1\) modulo 1320. Direct exact integer enumeration gives maximum index gap three in each cyclic list.

**Experiment outcome.** Some individual spokes have insufficient pressure margin for certain incoming directions. Choosing the angular separators after fixing the measured direction leaves every possible near-wall discrepancy cell too small. The remaining external requirement for full containment is a nonzero outer network reaching from this circle to infinity with no admissible exterior discrepancy chambers.
