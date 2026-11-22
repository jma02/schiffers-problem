# Soft disk at arbitrary frequency: a reversed trace at the singular center

Scale the wave number to one and let \(a>0\) be the true disk radius. Write \(r\) for the radial variable, \(\mu=x\cdot d/r\), and \(q_n=J_n(a)/H_n^{(1)}(a)\). With \(\varepsilon_0=1,\varepsilon_n=2\) for \(n\ge1\), the physical continuation is

\[
 U=e^{ir\mu}-\sum_{n\ge0}\varepsilon_n i^n q_n H_n^{(1)}(r)T_n(\mu).
\]

Let \(U^\#\) be its conjugate continuation (initially \(\overline{U(\bar r,\bar\mu)}\)). Both are holomorphic on the logarithmic cover of \(r\ne0\), with angular variable \(\mu\) entire. Define the single-valued entire regular standing wave

\[
 V=-\sum_{n\ge0}\varepsilon_n i^n q_n J_n(r)T_n(\mu).
\]

A positive winding changes \(U\) by \(-4V\), and \(U^\#\) by \(4 V^\#\). Thus \(D=U V^\#+U^\# V\) descends holomorphically to \(\mathbb C^*\times\mathbb C\). It is nontrivial. On a fixed real \(-1<\mu<1,\ \mu\ne0\), the leading real-axis term of \(D\) at large positive \(r\) is \(2\Re(e^{-ir\mu}V)\). The outgoing piece of \(V\) has nonzero leading amplitude on an interval near forward direction, by the nonzero disk far field and angular analyticity. The four frequencies \(\pm(1-\mu),\pm(1+\mu)\) are distinct. A nonzero coefficient prevents the resulting trigonometric polynomial from tending to zero; the remaining error in \(\sqrt rD\) is \(o(1)\). This also follows from the regular standing-wave far expansions in [hard-sphere-algebraic.md](hard-sphere-algebraic.md).

**Theorem.** Let a physical real common-zero arc of \(U,U^\#\) lie on an irreducible component \(C\) of \(D=0\). If its normalization has a closed path in \(r\ne0\) on which \(r\) winds nontrivially about zero, the arc is impossible. In fact an irreducible common-zero arc on which \(V\) and \(V^\#\) both vanish is impossible. Thus every possible nonconstant meridian-zero component has a single-valued holomorphic logarithm of \(r\) on its normalization, and this conclusion requires no algebraicity or finite topology of the proposed wall. A true-wall component \(r=a\) of course has zero winding.

**Scope.** The zero-winding alternative remains. This note does not prove uniqueness for the full planar soft disk.

## Experiment 1. Complex angular order near the center

Write \(\zeta+\zeta^{-1}=2\mu\), choosing \(|\zeta|\ge1\). In \(0<|r|\le1,\ |\arg r|\le\pi\), the \(n\ge1\) part of the scattered field equals

\[
 -\sum_{n\ge1}\frac{b_n(r)}{n!}
 \left\{\left(\frac{ia^2\zeta}{2r}\right)^n+
        \left(\frac{ia^2}{2r\zeta}\right)^n\right\},
 \quad
 b_n=n!q_nH_n^{(1)}(r)(2r/a^2)^n .
 \tag{1}
\]

At finite orders \(b_n(r)\) is bounded uniformly in that \(r\) range, by the integer-order Hankel series (the \(n=0\) term grows at most \(C_a(1+|\log|r||)\)). The full high-order sequence interpolates holomorphically by \(b_\nu=\Gamma(\nu+1)J_\nu(a)H_\nu^{(1)}(r)(2r/a^2)^\nu/H_\nu^{(1)}(a)\) in every sector \(|\arg\nu|\le\phi<\pi/2,\ |\nu|\ge N_{a,\phi}\). There

\[
 |b_\nu(r)-1|\le C_{a,\phi}/|\nu|,
 \tag{2}
\]

uniformly up to the physical radial cut on either side. To verify this, the normalized \(J_\nu(z)\Gamma(\nu+1)(2/z)^\nu\) is \(1+O(1/|\nu|)\) by its series uniformly for \(|z|\le\max(a,1)\) in that sector. For \(H_\nu^{(1)}(z)\), normalize by \(i\pi(z/2)^\nu/\Gamma(\nu)\) and use its expression through \(J_{-\nu},J_\nu\). The leading contribution after gamma reflection is \(\sum_{j\ge0}(-z^2/4)^j/[j!(1-\nu)_j]\). Outside disks of radius \(1/5\) around the positive integers, every factor of the rising factorial is at least \(1/5\) in modulus and its first \(\lfloor|\nu|/2\rfloor\) factors have modulus at least \(|\nu|/2\). The resulting initial error is \(O(1/|\nu|)\), and the remaining exponential-series tail is smaller. The \(J_\nu\) contribution is bounded by \(\exp(C_\phi|\nu|)\,|\nu|^{-2\Re\nu}\) after normalization, by Stirling and the lower bound for \(|\sin\pi\nu|\). This holds uniformly even as \(z\to0\) in the stated argument range, since \(\Re\nu>0\). Insert the removed disks, on slightly reduced sectors, by maximum modulus; the normalized Hankel functions are holomorphic in order there. The identically normalized leading factor of \(b_\nu\) is one. This proves (2), including absence of denominator zeros in the cones used. The conjugate incoming sequence has the same bounds with the corresponding conjugate order interpolation. See the defining identities in [DLMF 10.2](https://dlmf.nist.gov/10.2), [DLMF 10.4](https://dlmf.nist.gov/10.4), and [DLMF 5.5](https://dlmf.nist.gov/5.5).

For every fixed \(\delta>0\), the normalized series \(B_r(Z)=\sum_{n\ge1} b_n(r)Z^n/n!\) satisfies

\[
 B_r(Z)=e^Z(1+O_{\delta,a}(|Z|^{-1}))
 \quad\hbox{if }\Re Z\ge\delta |Z|,\quad |Z|\to\infty,
 \tag{3}
\]

uniformly in \(r\). Here are details of the complex saddle estimate. Put \(d(s)=b_s-1\). Sum from a fixed integer \(N\) large enough for (2) and enclose the integer poles by rays in the right-half-plane cone \(\arg s=\pm\phi\) from a fixed large radius, joined by a fixed contour crossing the real axis at \(N-1/2\). Use the kernel \((1-e^{2\pi i s})^{-1}\) with residues \(-1/(2\pi i)\). Close at radii \(R_j\) separated from the integers by \(1/2\), then let them increase to infinity; Stirling makes the outer integral tend to zero for each fixed \(Z\). For \(\theta=\arg Z\ge0\), the upper-ray kernel is \(1+O(e^{-2\pi\Im s})\), and the lower-ray kernel is \(O(e^{-2\pi|\Im s|})\); for \(\theta<0\) reverse the signs of the rays and use the reversed kernel. Every fixed contour piece is polynomially bounded in \(|Z|\). The nonexponentially damped upper-ray integral can be moved to \(\arg s=\theta\) after deleting the kernel and adjusting a fixed joining contour. Stirling on that ray, \(s=t e^{i\theta}\), bounds its absolute integrand by

\[
 C t^{-3/2}\exp\{\cos\theta\,t[1+\log(|Z|/t)]\}.
\]

Gaussian integration at \(t=|Z|\), with exponential tails away from the saddle, gives \(O(e^{\Re Z}/|Z|)\) uniformly in the cone. For detail the exponent loses at least \(c_\delta(t-|Z|)^2/|Z|\) on \(|Z|/2\le t\le2|Z|\); outside that interval its strictly concave rate loses a fixed fraction of \(|Z|\), and its upper tail thereafter decays exponentially in \(t\). For either exponentially damped ray at angle \(\pm\phi\), the Stirling rate including the kernel has maximum at most

\[
 |Z|\cos\phi\,\exp[-(2\pi-|\theta|-\phi)\tan\phi].
\]

Choose \(\phi<\pi/2\) sufficiently close to \(\pi/2\), but larger than every admitted \(|\theta|\), to make this upper rate less than \(\delta|Z|/2\). The same one-dimensional maximum estimate bounds the integrated tails by a polynomial in \(|Z|\) times \(e^{\delta|Z|/2}\). This proves (3) by restoring the unperturbed exponential series and finitely many terms. Absolute summation using only integer \(b_n=1+O(1/n)\) gives an error \(O(e^{|Z|}/|Z|)\), insufficient in tilted sectors.

**What worked.** Angular-order interpolation supplies the relative, sectorial Kelvin-wave estimate for the actual soft plane-wave coefficients.

**Where it stops.** The proof of (3) is in a fixed right-hand sector. It does not give a leading asymptotic on the imaginary axis, where complex-angular-order contributions need not be negligible.

## Experiment 2. Reverse the trace on a winding component

Lift a common-zero germ on the logarithmic cover along paths in the smooth normalization of \(C\) away from axes. The identity theorem propagates the two zero identities on each lift. If a closed path has nonzero radial winding, subtraction on return gives \(V=V^\#=0\) on the original germ. Both are entire in \((r,\mu)\). Continue the common-zero arc on a one-dimensional irreducible component \(C_0\) of \(V=V^\#=0\) in all of \(\mathbb C^2\); where its dimension is one the two analytic curves agree locally. If a vertical component \(\mu=\mu_0\) were relevant it could not contain a physical wall arc varying in \(\mu\). Nor does a fixed ray provide a bounded wall component; the trace statement below concerns nonvertical components. Both \(U\) and \(U^\#\) vanish along all paths on \(C_0\) off \(r=0\); since \(V,V^\#=0\), their radial logarithmic sheets may now be reset arbitrarily.

The series of \(J_n\), its Poisson integral, and \(|q_n|\le C^{n+1}(1+n)/(n!)^2\) give

\[
 \log^+|V(r,\mu)|\le C_a\big(1+|r|+(|r|(1+|\mu|))^{1/3}\big).
 \tag{4}
\]

Indeed \(|J_n(r)|\le (|r|/2)^n e^{|\Im r|}/n!\), \(|T_n(\mu)|\le[C(1+|\mu|)]^n\); sum the three-factorial exponential majorant, absorbing the single polynomial factor into \(C^n\). If \(q_0\ne0\), \(V(0,\mu)=-q_0\) is a fixed nonzero constant. If \(q_0=0\), then \(J_0(a)=0\), \(J_1(a)\ne0\) by ODE uniqueness, and \(J_2(a)=2J_1(a)/a\ne0\). Use the entire divisor \(V/r\) instead; its trace at zero is a nonzero multiple of \(\mu\), and its coefficient of \(r\) at \(\mu=0\) is nonzero by \(T_2(0)=-1\). There is a single regular divisor germ through \((0,0)\) given by \(\mu=O(r)\). The candidate \(C_0\) cannot contain it. Along \(r>0\) small and \(\mu=O(r)\) its two Kelvin exponents in (1) are \(a^2/(2r)+O(1)\) and \(-a^2/(2r)+O(1)\). At both arguments, the integer estimate \(b_n=1+O(1/n)\) gives an absolute error \(O(r e^{a^2/(2r)+O(1)})\), since their moduli are \(a^2/(2r)+O(1)\). The growing exponential dominates the other, the finite modes, and the bounded incident wave. Sheet invariance now rules out the candidate germ. Thus \(C_0\) has no points with \(r=0\) in either case.

For each integer \(p\ge2\), sum \(S_p(\mu)=\sum_{(r,\mu)\in C_0} r^{-p}\) with fiber intersection multiplicities. The entire-trace argument of [sphere-complex-trace.md](sphere-complex-trace.md) applies now with radial variable \(r\), rather than \(1/r\). For \(|\mu|\ge1\), Jensen at zero for \(V\) or \(V/r\) bounds its fiber count in \(|r|\le R\), \(R\ge1\), by \(C_a(1+R)(1+|\mu|)^{1/3}\) using (4). The local area bound \(O_K(R)\) for the rescaled divisor over a compact angular set is the same as before. In the \(V/r\) case near \(\mu=0\), take the Jensen and circular-mean center at a fixed small \(r_0\ne0\) where \((V/r)(r_0,0)\ne0\). On a smaller angular neighborhood it stays bounded below there; in the rescaled \(w=r/R\) coordinate use the disks centered at \(r_0/R\) and a larger radius covering the desired bidisk. The growth bound for \(V/r\) follows from (4) away from zero and maximum modulus inside a fixed unit disk. This verifies both the fiber and area steps for the cutoff trace proof. Hence \(S_p\) is entire.

For large \(|\mu|\), \(\zeta=2\mu+O(1/\mu)\). Fix any \(m\ge1\). Choose a small fixed \(\rho_m>0\). At \(|r|\le\rho_m\) put \(Z=ia^2\zeta/(2r)\). If \(|\Re Z|\ge\delta_m |Z|\) then for the positive sign use (3) on \(U\), and for the negative sign use it on \(U^\#\), whose main Kelvin argument is \(-Z\). The other angular-root exponent has modulus \(|Z|/|\zeta|^2=o(|Z|)\) and its whole series is bounded by \(Ce^{|Z|/|\zeta|^2}\), by the bounded integer-order coefficients. The incident wave has modulus bounded by \(e^{|r\mu|}\le e^{C_a\rho_m^2|Z|}\); choose \(\rho_m\) small enough for this exponent to be below \(\delta_m|Z|/2\). The logarithmic \(n=0\) and finite polynomial terms cannot compete with (3). Thus common zeros here must have \(|\Re Z|<\delta_m|Z|\). By first choosing \(\delta_m\) sufficiently small, and then \(|\mu|\) sufficiently large to replace \(\zeta/2\) by \(\mu\), this gives

\[
 \Re\big((\mu/r)^{2m}\big)\ge0
\]

for every such small root. For the other roots \(|r|>\rho_m\), Jensen and dyadic summation bound \(\sum |r|^{-2m}\le C_{a,m}(1+|\mu|)^{1/3}\). Thus the entire function \(P_{2m}=\mu^{2m} S_{2m}\) obeys

\[
 \Re P_{2m}\ge -C_{a,m}(1+|\mu|)^{2m+1/3}.
\]

Borel–Carathéodory and Cauchy give a polynomial of degree at most \(2m\), divisible by \(\mu^{2m}\). All the even traces are constant. The meromorphic fiber resolvent \(\sum(r^2-z)^{-1}\) therefore has the same germ and the same pole set in every fiber; all residues are negative integers. The irreducible curve can only take one radial value, by connectedness and countability of this fixed pole set. At any constant \(r=b\ne0\), the nonzero modes of \(V(b,\mu)\) cannot all vanish: their Chebyshev coefficients \(q_nJ_n(b)\) are nonzero for all sufficiently large \(n\) by large-order series. Thus no such component exists at all.

**What worked.** The regular field's angular growth has exponent \(1/3<1\), leaving the reversed radial moments constant. Center asymptotics control precisely the sectors responsible for negative even moments.

**Where it stops.** On a zero-winding normalization the logarithmic sheet can remain single-valued without forcing \(V\) to vanish. The entire divisor used in this trace then disappears.
