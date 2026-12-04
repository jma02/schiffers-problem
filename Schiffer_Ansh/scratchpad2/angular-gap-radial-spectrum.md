# Four angular blockers suffice on a macroscopic radial interval

A filled \(C^2\) planar Jordan host sufficiently Hausdorff-close to the unit disk is distinguished, at every \(7\le k\le7.5357\) and every single incidence, from any proposed distinct rival satisfying one row of this table. Radii are normalized by the enclosing-disk radius \(R=\max(1,\sup_{x\in W}|x|)\). For almost every radius in the given interval, every open arc avoiding the proposed rival's material must have angular length at most the indicated gap.

| Radial interval | Largest permitted material-free angular gap |
|---|---|
| \([0.15,0.30]\) | \(100^\circ\) |
| \([0.10,0.31]\) | \(1200/11\) degrees (about \(109.09^\circ\)) |
| \([0.20,0.25]\) | \(60^\circ\) |
| \([0.30,0.35]\) | \(60^\circ\) |

In particular, **a fourfold rotationally symmetric rival is excluded if its material meets every circle of normalized radius \(0.15\) to \(0.30\)**. One connected material component reaching from radius at most \(0.15\) to radius at least \(0.30\) suffices, since its radial projection is an interval and its rotations supply a point at least every \(90^\circ\). The true host needs no symmetry. The table itself permits asymmetric rivals with arbitrarily many components, with marks free to twist or jump as the radius changes. Thin radial branches can meet the test even with arbitrarily small material area. All angular measurements use the center of the enclosing disk. The host's admissible Hausdorff neighborhood is qualitative.

## From the geometry of each slice to a radial differential equation

Write \(B=B_1\) and \(\Omega\subset B\) for an open Dirichlet chamber. On the belt \(a<r<b\), suppose the complement of \(\Omega\) meets every angular arc of length greater than \(\pi/s\) on almost every circle. For \(v\in C_c^\infty(\Omega)\), the one-dimensional Dirichlet inequality on each free arc gives
\[
  \int_0^{2\pi}|\partial_\theta v(r,\theta)|^2\,d\theta
  \ \ge s^2\int_0^{2\pi}|v(r,\theta)|^2\,d\theta .
\]
Integrate with measure \(dr/r\) and pass to \(H^1_0(\Omega)\) by closure. Extend by zero in \(B\). Outside the belt retain all angular energy; inside it use this lower bound, retaining radial energy everywhere. Parseval therefore bounds the energy from below by the direct sum over Fourier modes \(n\in\mathbb Z\) of the radial forms
\[
  2\pi\int_0^1\left[|v_n'|^2+
       \frac{\nu_n(r)^2}{r^2}|v_n|^2\right]r\,dr,\qquad
  \nu_n(r)=
  \begin{cases}
     |n|,&r\notin(a,b),\\
     s,&a<r<b .
  \end{cases}                                                     \tag{1}
\]
Their eigenfunctions are regular at the center and vanish at the rim. Both the radial value and derivative match at \(a,b\). We only need to count radial modes through \(K_0=7.536\), so allowing separate completion of the radial forms creates no compactness requirement on the full comparison operator.

For each row of the table \(s\ge3/2\). For \(n=0\), (1) has at most the two modes of the ordinary order-zero disk through \(K_0\). For \(|n|=1\), comparison with the ordinary order-one disk gives at most two radial modes. For \(|n|\ge2\), (1) dominates the constant order \(3/2\) disk form, which has at most one radial mode through \(K_0\). Indeed its regular solution is a positive factor times \(\sin x-x\cos x\). This numerator increases from zero on \((0,\pi)\), decreases to a negative value on \((\pi,2\pi]\), and is still strictly negative at \(K_0\in(2\pi,5\pi/2)\), where it has been increasing. Thus it has exactly one zero up to \(K_0\).

For the two decisive counts, let \(F_n\) be the regular positive-near-zero solution of (1)'s equation at frequency \(K_0\), starting as \(J_n(K_0r)\). Sturm oscillation counts zeros up to the rim. A negative \(F_1(1)\) and the bound of two give exactly one order-one root. A positive \(F_4(1)\) and the bound of one give zero order-four roots. Raising \(|n|\) only raises the angular potential outside the belt, so larger orders have zero roots too.

At each interface, propagate the column \((F_n,F_n'/K_0)\) in the basis \((J_\nu,Y_\nu)\) and its argument derivatives. Its Wronskian is \(2/(\pi K_0r)\). The exact piecewise Bessel computation with outward-rounded balls gives the following strict signs.

| \(a,b\) | \(s\) | \(F_1(1)\) | \(F_4(1)\) |
|---|---:|---:|---:|
| \(0.15,0.30\) | \(1.8\) | \(-0.0088862376\ldots\) | \(0.0016352417\ldots\) |
| \(0.10,0.31\) | \(1.65\) | \(-0.0075583840\ldots\) | \(0.0002586201\ldots\) |
| \(0.20,0.25\) | \(3\) | \(-0.0350675377\ldots\) | \(0.0108667201\ldots\) |
| \(0.30,0.35\) | \(3\) | \(-0.0045224641\ldots\) | \(0.0091455478\ldots\) |

Consequently (1) has at most \(2+2+2+2=8\) directions through \(K_0^2\), counting angular multiplicities. Orthogonality to these at most eight radial-angular modes forces quotient strictly above \(K_0^2\); the modes of order at least four have the common strict lower bound from order four. Thus \(\lambda_9(\Omega)>K_0^2\) by min–max. The transfer computations and free-disk counts are reproducible with [the Arb checker](angular_gap_spectrum_check.py).

For an actual near-disk match, exterior containment and the wall contact theorem yield a strictly buried comparison. Fourteen strict conormal signs yield eight nodal pieces for one phase. On the connected chamber its first eigenvalue index is therefore at least eight by Courant and unique continuation, and the two independent physical phases give \(\lambda_9\le(kR)^2\). For sufficiently close hosts \(kR\le7.536\). The rival material lies in the chamber complement and supplies the needed zeros on the slices. This contradicts the upper count, including for a true wall with deep folds. [Band-wide sign certificate](radial-transfer-chambers.md) · [Transfer and strict burial](hausdorff-one-wave-near-disk.md)

## A threefold rival on \(7\le k\le7.50\)

The same computation at \(K_0=7.501\), \(a=0.04\), \(b=0.334\), \(s=3/2\) gives \(F_1(1)<-0.00390\) and \(F_4(1)>0.0000062\). The preceding comparison bounds on the number of roots still apply. Thus a \(120^\circ\) angular gap on this belt suffices throughout the slightly shorter nominal band \(7\le k\le7.50\), with a strict rescaling margin. The [same checker](angular_gap_spectrum_check.py) includes this additional pair of signs.

A connected threefold-invariant rival with connected exterior is a closed Jordan disk invariant under rotation about the reference center. Brouwer's fixed point theorem puts the center in the rival. If its maximum normalized radius exceeds \(0.50\), its radial projection spans the entire belt, and its threefold symmetry supplies the required gaps. If the radius is at most \(0.50\), the [one-wave quadrature guard](central-burial-quadrature.md) excludes the rival regardless of symmetry. Consequently **all connected threefold rivals** are excluded on \(7\le k\le7.50\), with no size condition on the rival and no symmetry of the true wall.

## Comparison with radial limits and the thin-circle test

The single-belt proof uses no limiting assumption about effective radiality and gives the tabulated tolerances directly. It complements the [nearly blocked circle test](angular-screen-certificate.md), which covers many staggered pieces at almost one radius and employs a different trace estimate. John's [approximate rotations of the true wall](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/approximate-rotations-one-wave.md) and the [shared cyclic group character bound](common-cyclic-character.md) require geometric symmetry information on the true wall for their symmetry hypotheses. Neither is used here.

The angular Poincaré bound is local in radius. A material-free angular sector larger than the stated angle on a positive-measure family of radii invalidates that row's comparison. Merely reaching the two endpoint radii with two unrelated components does not guarantee radial coverage between them. Trying to replace all angular energy everywhere by one scalar lower bound also loses angular multiplicities; keeping the exact Fourier order outside the selected belt is what makes the count eight.
