# Real and imaginary parts on each discrepancy component

Fix \(k>0\), one incident direction \(d\), and sound-soft obstacles \(D_1,D_2\) as in Problem 1. Suppose their far fields agree. Write \(E_j=\mathbb R^N\setminus\overline{D_j}\), let \(G\) be the unbounded component of \(E_1\cap E_2\), and take any connected component \(C\) of the open set \(E_2\setminus\overline G\) (or interchange indices). Such a component is bounded. There is one on at least one side if \(D_1\ne D_2\), since the regular open sets \(D_j\) are the interiors of their closures. The exterior field \(u_2\) solves Helmholtz throughout \(C\). On \(\partial C\cap\partial D_2\) its trace vanishes. Points of \(\partial C\cap E_2\) belong to \(\partial G\cap\partial D_1\), and the zero trace there follows from equality of the two fields in \(G\).

## Experiment 1. Can a complex plane wave generate more than one eigenfunction?

For any \(a,b\in\mathbb R\), put \(v=a\operatorname{Re}u_2+b\operatorname{Im}u_2\). If \(v\) vanishes on an open subset of \(E_2\), unique continuation gives \(v=0\) on the connected exterior. Along \(x=td\), the leading term is \(a\cos(kt)+b\sin(kt)\), with an error tending to zero. Taking \(kt=2\pi n\) and \(kt=2\pi n+\pi/2\) yields \(a=b=0\).

The real and imaginary parts belong to \(H^1_0(C)\), including for rough intersections. Indeed, each is in \(H^1(C)\), continuous on \(\overline C\), and zero on \(\partial C\). Truncation of the positive and negative parts below height \(\varepsilon\) gives \(H^1\) functions compactly supported in \(C\). They can be mollified there and converge in \(H^1\) as \(\varepsilon\downarrow0\). Thus both parts are weak Dirichlet eigenfunctions at \(k^2\). The first eigenvalue on a bounded connected open set is simple with strictly positive eigenfunction. Consequently

\[
  \lambda_1(C)< k^2,\qquad \dim_{\mathbb R} E_C(k^2)\ge2,\qquad
  \lambda_3(C)\le k^2 .
\]

For any a priori open container \(\Omega\supset C\), the min–max principle gives \(\lambda_3(\Omega)\le k^2\). A common ball containing both obstacles contains every such \(C\), since the exterior of the closed ball is connected to infinity. Its third eigenvalue equals its second, \(j_{N/2,1}^2/R^2\), where \(j_{\nu,1}\) is the first positive zero of \(J_\nu\). This recovers one-wave uniqueness when \(kR<j_{N/2,1}\), including \(4.493409\ldots\) in three dimensions. Gintides used complex-valued waves to improve the original Colton–Sleeman ball bound. [Gintides, 2005](https://doi.org/10.1088/0266-5611/21/4/001)

**What worked.** The independence holds on each individual connected component, so multiplicity cannot arise solely from identical frequencies on disconnected pieces.

**Where it stops.** Connected domains can have repeated higher eigenvalues. In a disk, \(J_1(kr)e^{i\theta}\) has independent real and imaginary parts and vanishes on every circle at a positive zero of \(J_1(kr)\). It is an entire standing wave, hence it supplies no scattering counterexample. This example shows exactly what the interior multiplicity argument misses.

## Experiment 2. Can one place a geometric lower bound on every component?

Choose any nonzero \(v\) as above. Its orthogonality to the positive ground state forces both signs to occur. Testing the weak equation with \(v_+\) and \(v_-\) shows that their Rayleigh quotients are both \(k^2\). On the disjoint open sets \(C_\pm=\{\pm v>0\}\), the corresponding truncations belong to \(H^1_0(C_\pm)\) by the same compact-support argument. The Faber–Krahn inequality yields

\[
 |C_\pm|\ \ge\ \omega_N (j_{N/2-1,1}/k)^N,\qquad
 |C|>2\,\omega_N(j_{N/2-1,1}/k)^N ,
\]

where \(\omega_N\) is unit-ball volume. To see the strictness of the second bound, equality would force the two sign sets to be balls up to null sets by the equality case of Faber–Krahn. They have disjoint interiors and their closures cover \(C\), because \(C\) is open and the measure of its remainder would be zero. In dimension \(N\ge2\), even two tangent closed balls with disjoint interiors have union whose interior is just the disjoint union of their open balls. The connected open \(C\) could not meet both. This proves strictness without a smoothness assumption on \(\partial C\).

**What worked.** An arbitrarily large nested pair \(D_1\subset D_2\) is distinguishable whenever every component of \(D_2\setminus\overline{D_1}\) has volume at most the displayed threshold. This permits thin shells around large obstacles. For a nonnested pair, filled pockets behind the union can be part of a discrepancy component, so its volume must be measured using \(G\).

**Where it stops.** The spectral inequalities give only a lower bound on the volume of a possible discrepancy. At large \(k\) many geometries satisfy this necessary condition. The Neumann version has no Dirichlet sign-domain volume estimate.

## A further test. Must the complex phase wind inside a discrepancy?

Let \(C\) be a connected sound-soft discrepancy as above and \(O\) any connected component of \(\{x\in C:u_2(x)\ne0\}\). Some closed loop in \(O\) has nonzero winding under \(u_2/|u_2|\). In particular, a simply connected \(C\) must contain an interior common zero of the two real eigenfunctions.

Suppose instead every loop in \(O\) has degree zero. Then the circle-valued phase lifts to a smooth real function \(\varphi\) on \(O\), with \(u_2=\rho e^{i\varphi}\), \(\rho=|u_2|\). The Helmholtz equation gives the divergence-free current \(J=\operatorname{Im}(\overline{u_2}\nabla u_2)=\rho^2\nabla\varphi\). Let \(\chi_\varepsilon(s)\) increase linearly from zero to one on \([\varepsilon,2\varepsilon]\), constant elsewhere. Use the compactly supported test \(\chi_\varepsilon(\rho)\arctan\varphi\) on \(O\). Its support is compact there because \(\rho\) is continuous and vanishes on \(\partial O\), including the portion in \(\partial C\). Integration by parts gives

\[
 \int_O \chi_\varepsilon(\rho)\frac{\rho^2|\nabla\varphi|^2}{1+\varphi^2}
 =-\int_O \chi'_\varepsilon(\rho)(\arctan\varphi) J\cdot\nabla\rho .
\]

The right hand side is bounded in absolute value by \(\pi\int_{\{0<\rho\le2\varepsilon\}\cap O}|\nabla u_2|^2\), which tends to zero. Fatou's lemma forces \(\nabla\varphi=0\) on \(O\). This gives a constant real linear relation between the real and imaginary parts there, contradicting Experiment 1. If \(C\) were simply connected and zero-free then \(O=C\), which proves the stated corollary.

**What worked.** A phase with a single-valued real argument cannot sustain a bounded component with Dirichlet walls. Bounded testing by \(\arctan\varphi\) handles even an unbounded choice of lift near the boundary.

**Where it stops.** Vortices and holes both support nonzero winding. On a disk or a concentric annulus between consecutive radial zeros, \(J_1(kr)e^{i\theta}\) exhibits the two possibilities. These local eigenfunctions do not satisfy the plane-wave scattering behavior at infinity.
