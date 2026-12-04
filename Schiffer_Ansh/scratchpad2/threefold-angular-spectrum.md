# Rotating equilateral triples exclude all connected threefold rivals through 7.5357

Let the true obstacle be any filled \(C^2\) Jordan solid sufficiently Hausdorff-close to the unit disk. For every single incident direction and \(7\le k\le7.5357\), its measured complex far field distinguishes it from **every other connected admissible rival with threefold rotational symmetry about the reference center**. The true host can have deep exterior folds and need not share the rival's symmetry.

More generally the rival can be disconnected and asymmetric, provided that on almost every normalized circle \(0.10<r<0.31\) its material contains the three vertices of some equilateral triangle centered at the origin. The triangle may rotate in an arbitrary manner as the radius changes. Additional material anywhere is allowed. As in the [angular-gap theorem](angular-gap-radial-spectrum.md), normalize the enclosing disk of the true host to radius one. The permitted host neighborhood is qualitative.

## A Fourier inequality for three angular zeros

Suppose \(v\in C_c^\infty(\Omega)\) is extended by zero in the unit disk and each triangle belongs to the chamber complement. At a fixed radius in the belt put \(f(\theta)=v(r,\theta)=\sum_n f_ne^{in\theta}\). If the three zeros start at angle \(\theta_0\), taking the finite Fourier transform of their three values gives
\[
       \sum_{n\equiv q\pmod3}f_ne^{in\theta_0}=0
         \qquad(q=0,1,2).
\]
In residue 1, solve for \(f_1e^{i\theta_0}\) in terms of the other coefficients. Their indices are \(-2\) and exactly one signed representative of each absolute integer \(m\ge4\) not divisible by three. Give the \(-2\) term weight 3 and the others weights \(m^2-4\). Weighted Cauchy–Schwarz gives
\[
 |f_1|^2\ \le\
 C\left[3|f_{-2}|^2+
 \sum_{\substack{n\equiv1\ (3)\\|n|\ge4}}(n^2-4)|f_n|^2\right],
 \qquad
 C=\frac13+\sum_{\substack{m\ge4\\3\nmid m}}\frac1{m^2-4}.
\]
The conjugate residue gives the identical inequality for the \(-1\) coefficient with the \(+2\) term. This holds for complex functions too. No measurable angle choice is required in the resulting inequality. Retain the original angular energy in residue zero. Since \((1.65^2-1)C<1\), these inequalities imply
\[
      \sum_n n^2|f_n|^2\ \ge\ \sum_n p_n|f_n|^2,\qquad
 p_n=\begin{cases}
 n^2,&3\mid n,\\
 1.65^2,&|n|=1,\\
 1,&|n|=2,\\
 4,&|n|\ge4,\ 3\nmid n.
 \end{cases}                                                       \tag{1}
\]
One rigorous bound is \(C<0.578576\), obtained by summing through 600 with rational arithmetic and bounding the remaining terms by \(1/599\). In particular the argument also works when the rest of the chamber lacks any cyclic invariance.

## The comparison spectrum

Integrating (1) with \(dr/r\) and passing to \(H^1_0(\Omega)\) bounds the full physical energy below by the separate radial forms having Bessel order \(|n|\) outside \(0.10<r<0.31\) and order \(\sqrt{p_n}\) within it. Their regular left solutions at \(K_0=7.536\) are propagated by continuity of radial value and derivative, using the ordinary Bessel Wronskian at both interfaces, exactly as in the [piecewise radial comparison](angular-gap-radial-spectrum.md).

* Orders zero and three retain the free problem. They contribute at most two and one radial modes respectively.
* The radial form for order one dominates the free order-one problem, which has only two radial modes through \(K_0\). The propagated outer-rim value is below \(-0.00755\), hence exactly one zero occurs.
* The order-two form also dominates the free order-one radial form. Its outer-rim value is below \(-0.01534\), hence it too contributes only one radial root.
* The order-four form dominates the free order-two radial form, which has only one radial mode. At the rim its solution exceeds \(0.0006048\), hence it has no root. Every higher order dominates the order-four form, including unchanged orders divisible by three.

Here the root counts use Sturm oscillation and the positive regular solution near zero. Consequently there are at most \(2+2+2+2=8\) comparison directions through \(7.536^2\), with a common strict lower gap for orders at least four. Min–max gives \(\lambda_9(\Omega)>7.536^2\). The [Arb and exact rational checker](threefold_angular_check.py) verifies all signs, counts and the Fourier constant.

A matching distinct near-disk rival would give a strictly buried discrepancy chamber with \(\lambda_9\le(kR)^2\le7.536^2\) by fourteen measured pressure signs and the independent second phase. The rotating triple condition therefore rules it out. For a connected threefold-invariant rival, connected exterior and smooth boundary make it a closed Jordan disk. Brouwer's fixed point theorem puts the rotation center in that disk. Its radial image contains every radius up to its maximum. If that maximum exceeds \(0.50\), its orbit yields the required triple on every circle in the belt. At maximum radius at most \(0.50\), the [central one-wave positive gap](central-burial-quadrature.md) excludes it. [Pressure signs on the full band](radial-transfer-chambers.md) · [Transfer to folded true walls](hausdorff-one-wave-near-disk.md)

## What worked and what remains

Replacing the angular energy by the single lowest interval eigenvalue had given the threefold result only through \(7.50\). The relative phases at three exact zeros impose three independent Fourier residue constraints. Retaining the energy of orders two and four separately closes the remaining part of the band. A pair of antipodal zeros instead couples the two equal-energy dipole coefficients in one residue. Formula (1) therefore does not apply directly to twofold rivals.
