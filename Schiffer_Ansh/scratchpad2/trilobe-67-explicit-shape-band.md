# A quantitative frequency and shape band for the nonconvex three-lobed obstacle

Write \(k_0=6.7,\ \rho_0(\theta)=1+.12\cos(3\theta)\), and use \(\|h\|_{2,\infty}=\max_{0\le j\le2}\|\partial_\theta^j h\|_\infty\). Every one prescribed incident direction identifies a planar sound-soft \(C^2\) radial obstacle \(\rho\) among **all admissible sound-soft rivals** if

\[
                   \left\|(k/k_0)\rho-\rho_0\right\|_{2,\infty}
                          \le 2.5\times10^{-8}.
\]

In particular, for the original fixed nonconvex wall the frequency band includes \(|k-6.7|\le1.4\times10^{-7}\). One simultaneous rectangular choice is \(\|\rho-\rho_0\|_{2,\infty}\le10^{-8},\ |k-6.7|\le8\times10^{-8}\), with no restriction on the shape or location of a rival. Dilation gives the statement from the normalized frequency \(k_0\): any equal-data pair retains its equality after a common physical rescaling. The original unknown obstacle is determined separately at each single frequency and direction.

## Residual on a moving wall

At \(k_0\) retain the same frozen physical outgoing trial \(T_\delta\) and set \(Q(\theta,\delta)=\partial_rT_\delta(\rho_0,\theta)\). The [Arb checker](trilobe-67-shape-radius.py) bounds the three uniform wall norms \(\|Q\|_\infty,\|Q_\theta\|_\infty,\|Q_{\theta\theta}\|_\infty\) by \(19.207,\ 100.036,\ 1496.422\). The derivatives here include the variation of \(\rho_0(\theta)\). [Complete output](trilobe-67-shape-radius.log) · [Frozen field check](trilobe-first-ring-k67.md)

For details, let \(P\) be the original rectangular Fourier projection of \(Q\), \(h_0=\pi/1152\) the wall step and \(g=\pi/1320\) the incidence step. The centered second-difference proof gives \(\|\partial_\theta^2 P\|\le C_t\), and bilinear interpolation bounds \(\|P\|\) by the maximum of its grid norms plus the certified error. From the rounded grid, measure adjacent wall secants of the complex trial by the sum of the two coordinate absolute values. A grid derivative differs from its secant by at most \(h_0 C_t/2\). At a nearest grid point in the full angular rectangle the additional variation of \(\partial_\theta P\) costs at most \(h_0 C_t/2+(38g/2)\|\partial_\theta P\|\), by Bernstein in the incidence variable. Absorb the last term. For each of the first two wall derivatives the difference between \(P\) and \(Q\) is smaller than \(10^{-12}\). Indeed the pure wall-angle strip tail of that derivative is explicit, and the projected incidence remainder is bounded by \(651\cdot325^j\) times the incident-angle radial-derivative tail. The secant and norm evaluations include the rigorously rounded grid errors. The simultaneous reflection supplies the other half of each wall-angle grid.

Put \(s=\rho-\rho_0\) in the normalized geometry, with \(\epsilon=2.5\times10^{-8}\). Taylor's formula gives
\[
 T_\delta(\rho_0+s,\theta)-T_\delta(\rho_0,\theta)
     =sQ+s^2\int_0^1(1-t)\,T_{\delta,rr}(\rho_0+t s,\theta)\,dt .
\]
Let \(B_0,B_1,B_2\) bound the first three angular norms, starting from order zero, of the radial second derivative in the last integrand, uniformly in \(t\). To obtain them bound the polar partial derivatives through order four throughout \(.87\le r\le1.45\) by the Hankel order-recurrence sums at \(r=.87\). The modulus of each order decreases along the positive axis, by Nicholson's formula. Apply the angular chain rule with slope bound \(.39\) and second angular derivative bound \(1.17\) on the intermediate walls. The resulting increases in the reference wall residual norms of orders \(0,1,2\) are at most \(\epsilon W_0,\epsilon W_1,\epsilon W_2\), where, writing \(Q_j=\|\partial_\theta^jQ\|_\infty\),
\[
\begin{aligned}
 W_0&=Q_0+\epsilon B_0/2,\\
 W_1&=Q_0+Q_1+\epsilon(2B_0+B_1)/2,\\
 W_2&=Q_0+2Q_1+Q_2+\epsilon(4B_0+4B_1+B_2)/2.
\end{aligned}
\]
The original radial barrier and star multiplier apply unchanged, since the moving radius remains in \([.87,1.13]\) and its first two derivative bounds remain \(.39,1.17\). The additional physical divided-pressure error incurred by the new residual is
\[
 A_{\rm extra}=(2481 W_0+358 W_1+.331 W_2)\epsilon .
\]
This bounds the difference between the native and trial **increases in the comparison budget** on the wall derivative and on every divided spoke up to the reporting circle. The trial radial derivative itself moves by at most \(\epsilon\sup|T_{rr}|\). For the near-wall divided trial on a marked ray, compare the two points with the same fractional progress along the radial segment from the respective wall to the fixed reporting circle. Writing the divided trial as an average of \(T_r\), every point in this average moves by at most \(\epsilon\). Hence it pays the same budget \(\epsilon\sup |T_{rr}|\). Their sum is below \(0.0025\). [Physical barrier](three-lobe-uniform-conormal.md)

## Retaining every exterior and interior test

The conormal-sign verifier accepts endpoint projections with margin \(0.004\) per sum of absolute scalar coefficients, paying less than \(0.001443\) in all the original comparisons. The new \(0.0025\) budget fits inside the remaining margin. The original near-wall divided path margin exceeds \(0.005677\), so every selected spoke remains nonzero until it reaches the first reporting circle. These comparisons use the accepted test directions and wall angles of the original symmetric reference. Symmetry of the perturbed wall is unnecessary.

For every point \(r\ge1.45\), the fixed outgoing trial is evaluated at the very same physical point for both the reference and the perturbed graph. The increase in its Green-comparison bound is at most
\[
 E_{\rm extra}=\big[32W_0+(\sqrt8/2)(67 W_0+13W_1)\big]\epsilon<0.009 .
\]
The minimum margin on the 124 covering circles of the original proof exceeds \(0.00957\); the connecting ray and far-tail margins are still larger. The perturbed near-wall sector area is at most \((\pi/24)[1.45^2-(.88-\epsilon)^2]\), safely subcritical. The unchanged annuli between reporting circles retain their radial eigenvalue bounds. Thus every other native nonzero component is excluded, giving containment of arbitrary matching soft rivals. The fourteen alternating conormal signs force eight interior Dirichlet cells in a strict nested discrepancy; they would cost area \(8\pi(2.4)^2/k_0^2\), greater than the perturbed total area \(\pi[1+.12^2/2+2(1.12)\epsilon+\epsilon^2]\). The same-sided contact argument handles a nested touching rival. [Original all-rival proof and path margins](trilobe-full-uniqueness.md)

**What worked.** Taylor expansion in the signed radius perturbation measures the complete wall derivative \(Q_\theta\) directly. Estimating its radial and angular contributions separately lost most of the allowable deformation radius. Scaling the graph first treats frequency variation without perturbing the incident phase at remote physical radii. The numerical radii here are sufficient lower bounds on the size of the uniqueness neighborhood.
