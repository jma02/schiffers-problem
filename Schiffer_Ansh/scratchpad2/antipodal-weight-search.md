# Single-belt Fourier weights for an antipodal pair

This experiment tested whether the [threefold Fourier comparison](threefold-angular-spectrum.md) adapts to a connected twofold rival extending to radius \(0.50\). In each radius slice with antipodal zero marks, the even and odd Fourier sums vanish separately at one angle. In the even residue choose interior-belt angular coefficients \(p_0,p_2,p_4,p_6,p_8\), with \(p_8\) used at all higher even orders. For the even mean the weighted Cauchy–Schwarz condition is
\[
 p_0\!\left[\frac2{4-p_2}+\frac2{16-p_4}+\frac2{36-p_6}
       +2\sum_{\substack{n\ge8\\2\mid n}}\frac1{n^2-p_8}\right]\le1.
\]
An even-sector count of three would follow by excluding the second radial modes in orders zero and two, and the first mode in orders four and higher. The search checked the corresponding radial endpoint signs for inner radii \(0.005,0.015,\ldots,0.245\), outer radii \(0.245,0.250,\ldots,0.50\), nonnegative weights in steps of \(0.05\), at frequency \(7.016\). The cost of the remaining high orders is truncated after 1000 with additive \(0.0011\). Bessel values are converted to machine precision for this exploratory scan. [Reproduce the search](antipodal_weight_search.py)

The smallest product found was about \(1.07192\), at radii \(0.005,0.46\) and weights \((1.10,0.75,3.40,1.10,1.10)\). Thus the chosen mesh supplied no feasible positive certificate. This is not a proof of infeasibility for the continuous choices or for multiple belts. The endpoint sign scan is a search filter, not a substitute for rigorous radial root counts. Antipodal marks leave the opposite dipoles in the same residue, which is a second difficulty independent of the even-sector budget. At the full endpoint \(7.5357\), a separate [straight-slit variational checker](antipodal_slit_countercheck.py) gives a genuine nine-mode obstruction to methods based only on a central exclusion radius of \(0.72\) and the ninth chamber eigenvalue.
