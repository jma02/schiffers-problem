# A positive comparison charge at twice the lifting mass

In dimension three, any smooth sound-soft obstacle with capacitary radius \(a=\operatorname{cap}(K)/(4\pi)\) and \(ka\le0.373\) is identified against every admissible soft rival by one prescribed plane wave. This uses the scalar trial of [the phase-hull certificate](equilibrium-phase-hull-check.js) but changes the operator used to control its remaining wall error.

## 1. A two-sided screened charge with controlled mass

Write \(C=4\pi a\), \(p=N*\mu\) for the usual Newtonian equilibrium potential, and \(Y_\ell=e^{-\ell|x|}N\). Let \(V_\ell\) be the two-sided decaying solution of \((-\Delta+\ell^2)V=0\) with trace 1, and \(\rho_\ell\) its positive surface charge. The maximum principle puts \(0<V\le1\), and its two normal derivatives have opposite signs at the wall. Also \(V_\ell=Y_\ell*\rho_\ell\). With \(z=\ell a\) put \(L=1+z+z^2/3\). Then

\[
 \rho_\ell(\partial K)\le CL,\qquad N*\rho_\ell\le M p,\qquad M\log M=zL,\quad M\ge1. \tag{1}
\]

For the first assertion minimize \(\int(|\nabla V|^2+\ell^2V^2)\), whose value for the screened lift is \(\rho_\ell(\partial K)\). Use the trial \(h(p)=p\exp[-z(1/p-1)]\), extended by one on the solid. By coarea and conductor flux, \(\int|\nabla h(p)|^2=C\int_0^1 h'(s)^2ds\), identical to the energy of this trial for the radius-\(a\) ball. Each level set \(\{p\ge s\}\) has capacity \(C/s\), hence volume at most that of the radius-\(a/s\) ball. Layer cake therefore bounds the \(L^2\)-mass of the trial by that for the same ball. There the exterior trial is exactly \((a/r)e^{-\ell(r-a)}\), with exterior screened energy \(C(1+z)\) by its wall derivative. The constant inside adds \(Cz^2/3\).

For the other assertions let \(v=N*\rho_\ell\). Under \(N(x-y)d\rho_\ell(y)/v(x)\) the mean distance from \(x\) is at most \(aL/v(x)\). Thus \(Y_\ell*\rho_\ell(x)\ge v(x)e^{-zL/v(x)}\) by Jensen. Since this Yukawa trace is one, \(v\log v\le zL\) on the wall. Both \(v\) and \(Mp\) are harmonic on either side and decay at infinity, giving (1). More generally, for any \(m>0\), let \(b_\rho=(N-Y_m)*\rho_\ell\). The same calculation, with monotonicity of \(v(1-e^{-maL/v})\), gives

\[
 b_\rho(x)\le Mp(x)[1-e^{-maL/(Mp(x))}]. \tag{2}
\]

## 2. A positive weight for the full boundary inverse

Use mass \(m=k\) for the *linear lift* \(V[f]\) of unknown wall data \(f\). Its outgoing continuation with the same surface charge is \(W[f]=V[f]+2k^2G_k*V[f]\). Define the residual operator \(T f=(W[f]-V[f])|_{\partial K}\). For any positive surface source \(\rho\), put \(w=Y_k*\rho\), \(v=N*\rho\). Then \(|f|\le w\) on the wall implies \(|V[f]|\le w\) on both sides. Since \(k^2N*Y_k=N-Y_k\),

\[
 |Tf|\le2(v-w)\quad\hbox{on the wall},\qquad |W[f]|\le 2v-w\quad\hbox{in the exterior}.
\]

Suppose \(3w-2v\ge D>0\) on the wall. In the sup norm weighted by \(w\), the inverse of \(1+T\) then exists by the Neumann series, because \(|Tf|\le w-D\) when \(|f|\le w\) and \(w\) is bounded. More precisely, any datum \(g\) with \(|g|\le D\) has inverse \(|(1+T)^{-1}g|\le w\). This follows by iterating \(f_{j+1}=g-T f_j\) from zero inside the order interval. Hence any bounded wall residual \(g\) has an outgoing solution of modulus at most \((2v-w)\|g\|_\infty/D\).

Choose \(\rho=\rho_{2k}\), with \(z=2\kappa\), \(\kappa=ka\). The exact kernel identity is

\[
 3Y_k-2N=Y_{2k}-N(1-e^{-kr})(2-e^{-kr}).
\]

Let \(\gamma=1.0972\). The scalar inequality \((1-e^{-u})(2-e^{-u})\le\gamma u\) holds for \(u\ge0\). The [rational checker](soft-yukawa-two-masses-check.py) verifies it by locating the critical points of \(\gamma u-2+3e^{-u}-e^{-2u}\). Equations (1)–(2) now give

\[
 D=1-\gamma\kappa L,\qquad
 |W[(1+T)^{-1}g](x)|\le\|g\|_\infty
 \frac{Mp(x)[2-e^{-\kappa L/(Mp(x))}]}{1-\gamma\kappa L}. \tag{3}
\]

## 3. Certifying the larger radius

Use the single outgoing trial \(cG_k*(I\mu)\), with \(c=1.0427993-0.2938224i\), \(|c|<1.08341\). On the wall, after removing the incident phase, the kernel average is \(\int e^{iu}\,dP\) for a positive measure of mass one and mean delay at most \(2\kappa\). Its delay is \(u=k(|x-y|-d\cdot(x-y))\). At \(\kappa_0=0.360611\) the prior phase-hull interval check bounds the wall residual of this trial by \(0.4685\) uniformly among all such measures. At \(\kappa_*=0.373\) a measure with mean at most \(2\kappa_*\) can have its delays multiplied by \(\kappa_0/\kappa_*\). Since \(|e^{iu}-e^{iv}|\le|u-v|\), the original residual is bounded by

\[
 r_*=0.4685+2(1.08341)(\kappa_*-\kappa_0).
\]

Take \(Q=2^{1/3}\pi\), \(t=\kappa/Q\). At \(p(x)\le t\), the trial and its actual residual correction give total scattered modulus at most

\[
 (1.08341)t + r_*\frac{Mt[2-e^{-\kappa L/(Mt)}]}{1-\gamma\kappa L}. \tag{4}
\]

The right side increases with \(\kappa\) wherever its denominator is positive, since \(v(2-e^{-b/v})\) increases in \(v,b\). Exact rational arithmetic bounds (4) by \(0.999\) at \(\kappa=0.373\). By continuity one may increase \(t\) slightly and retain strict modulus less than one. The open exterior sublevel \(\{p<t\}\) is connected by the harmonic minimum principle. It contains no rival wall, by continuation from the unbounded common exterior. Thus any discrepancy is confined to a set of capacity \(C/t\), of volume strictly below the two-ball Dirichlet discrepancy cost \(2(4\pi/3)(\pi/k)^3\). This excludes every rival.

**What worked.** The surface charge defining a positive bound for the trace inversion may use a different screening mass from the operator itself. At masses \(k\) and \(2k\), an exact factorization limits the wall loss by \(1.0972\kappa L\). The result extends the previous optimum for the original inverse estimate while keeping its same incident trial. **Where it stops.** The signed-kernel estimate uses the total mass of \(\rho_{2k}\) and the worst value of one scalar function. The attained radius is a sufficient one and the optimal positive comparison charge has not been determined.
