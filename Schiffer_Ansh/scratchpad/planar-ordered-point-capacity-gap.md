# One planar far-field point orders nested soft obstacles at low frequency

Let $K\subset D\subset\overline B_R(x_0)$ be two filled bounded sound-soft obstacles with compact $C^2$ boundaries and connected exteriors in the plane. Their number of components, wall curvature, mutual separation and relative capacities can be arbitrary. Write $c_E=\operatorname{cap}_{\log}(E)$ for ordinary planar logarithmic capacity and

\[
\epsilon=kR,\qquad L=\log(1/\epsilon),\qquad C_E=\log(2/(kc_E))-\gamma+i\pi/2.
\]

Use the far-field convention $U^s(r\omega)=e^{ikr}F(\omega,d)/\sqrt r+O(r^{-3/2})$ and $a_k=e^{i\pi/4}/\sqrt{8\pi k}$. There are universal $\epsilon_0,C>0$ such that for every $0<\epsilon<\epsilon_0$, every incoming $d$ and every receiver $\omega$,

\[
-\frac{e^{-ik(d-\omega)\cdot x_0}}{a_k}\big(F_D(\omega,d)-F_K(\omega,d)\big)
=\frac{2\pi\log(c_D/c_K)}{C_D C_K}(1+e),\qquad |e|\le C\epsilon\log(1/\epsilon).
\tag{1}
\]

The error is relative to the capacity **gap**, including arbitrarily small gaps. In particular the real part of the left hand side is at least

\[
\pi\,\frac{\log(c_D/c_K)}{\log(2/(kc_D))-\gamma}\,\frac{1}{\log(2/(kc_K))-\gamma}
\]

after decreasing the universal $\epsilon_0$. Any proper inclusion of these smooth filled solids has $c_K<c_D$. For $K=\varnothing$, use the limiting fraction $2\pi/C_D$ in (1). Translation covariance reduces the proof to $x_0=0$. Constants below are absolute, and no shape-dependent small-frequency threshold is used.

## 1. Static data and coercivity on a fixed reporting circle

Let $G_E$ be the exterior logarithmic Green function with pole at infinity. With the mass-one equilibrium measure $\mu_E$ it is

\[
G_E(x)=\int\log(|x-y|/c_E)\,d\mu_E(y).
\]

It vanishes on all the walls, is positive in the exterior, and $\int_{\partial E}\partial_{\nu_E}G_E=2\pi$ with $\nu_E$ pointing into the fluid. Work at radius $A=2R$, and, for the energy estimate, scale spatial coordinates by $A$ so that its circle is the unit circle and the occupied set is in $\overline B_{1/2}$. Set $z=kA=2\epsilon$, $B=\log(A/c_E)$, $a=-\Re\{zH'_0(z)/H_0(z)\}\asymp 1/L$, and $b=\operatorname{cap}_{B_A}(E)/(2\pi)$. The static condenser is zero on $E$ and one on $S_A$. Comparing it to $G_E/\log(3R/c_E)$ gives

\[
\frac1{\log(3R/c_E)}\le b\le\frac1{\log2}.
\]

The lower estimate follows by comparing outward inner normal derivatives and integrating; the upper bound is condenser capacity monotonicity. In particular $B\ge\log 2$ and $b\gtrsim 1/B$.

On the outer circle the exact outgoing Dirichlet-to-Neumann multipliers, in scaled coordinates, are $\lambda_m=z H'_{|m|}(z)/H_{|m|}(z)$ for $H_j=H_j^{(1)}$. For $m\ne0$, $|\lambda_m+|m||\le z$ by the derivative recurrence and $|H_{j-1}/H_j|\le1$. The latter follows from the positive Nicholson order integral. For $m=0$, with $C_A=\log(2/z)-\gamma+i\pi/2$, the convergent small-argument series give

\[
\lambda_0=-1/C_A+O(z^2),\qquad |\lambda_0|\lesssim 1/L.
\]

For the error field use the usual outgoing variational form $\mathfrak a(v,w)=\int(\nabla v\cdot\nabla\bar w-z^2v\bar w)-\langle\Lambda v,w\rangle$ in the scaled punctured unit disk. Extend zero-trace wall functions by zero into the solid. Write $v_m$ for the outer Fourier coefficients, with $v_0$ the boundary mean, and use the energy

\[
\mathcal N(v)^2=\|\nabla v\|_2^2+\sum_{m\ne0}|m||v_m|^2+(a+b)|v_0|^2.
\]

We have $\Re\mathfrak a(v,v)\gtrsim\mathcal N(v)^2$. For the additional $b$ term, lift the mean-zero trace to the fixed free collar $3/4<|x|<1$ with zero inner trace and Dirichlet energy bounded by $C\sum_{m\ne0}|m||v_m|^2$. Subtracting the lift leaves the constant outer trace $v_0$; the condenser minimum bounds its energy below by $2\pi b|v_0|^2$. The disk Poincaré inequality with boundary mean gives $\|v\|_2\lesssim\|\nabla v\|_2+|v_0|$ for the zero extension. Since $z^2/a\to0$, the negative volume term is absorbed uniformly. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Small-argument series](https://dlmf.nist.gov/10.8.E2)

## 2. Match an entire logarithmic Green profile, including its multipoles

Set $W=G_E/C_E$ and $V=U_E-W$ in the scaled disk outside $E$. Both summands vanish on the wall, and $|W|\le C$ uniformly in the disk by the equilibrium formula and the maximum principle. On its outer circle $W_0=B/C_E=1-C_A/C_E$ and $\partial_rW_0=1/C_E$. For $m\ne0$,

\[
|W_m|\le 2^{-|m|}/(2|m|\,|C_E|),\qquad \partial_rW_m=-|m|W_m.
\]

These expressions follow by expanding $\log|x-y|$ in the equilibrium potential when $|x|=2R$. Put $I=e^{izd\cdot x}$ and $f=(\partial_r-\Lambda)(I-W)$ at unit radius. The constant cancellation gives $|f_0|\lesssim z^2$: $I_0=J_0(z)=1+O(z^2)$, $\partial_r I_0=zJ'_0(z)=O(z^2)$ and $1-W_0=C_A/C_E$. The other modes give $\sum_{m\ne0}|f_m|^2/|m|\lesssim z^2$ by the preceding $W$ estimates and $\|I-I_0\|_{H^1(S^1)}+\|\partial_rI\|_{L^2(S^1)}\lesssim z$. The weak equation for $V$ has this boundary load and the volume load $z^2W$. Testing and applying §1,

\[
\mathcal N(V)\lesssim z+z^2/\sqrt{a+b}\lesssim z.
\]

In particular $|V_0|\lesssim z/\sqrt{a+b}$ and the nonconstant trace has $H^{1/2}$ norm at most $Cz$.

Return to physical coordinates at the reporting circle of radius $S=4R$. For $m\ge1$, transfer the outgoing part from $A$ to $S$ by $T_m=H_m(2z)/H_m(z)$. The recurrence $(t^m H_m)'=t^m H_{m-1}$ and the order bound yield $|T_m|\le e^z 2^{-m}$ and $|T_m-2^{-m}|\le (e^z-1)2^{-m}$. The incident modes other than zero have total absolute Fourier sum $O(z)$ at both radii, as follows by expanding the plane exponential in the Wiener algebra. The nonconstant error in ${U_E-W}|_{S}$ is therefore $O(z)$ pointwise. For the mean,

\[
(U_E)_0(S)=J_0(2z)+T_0((U_E)_0(A)-J_0(z)),\qquad
T_0=C_S/C_A+O(z^2),\quad C_S=C_A-\log 2.
\]

Because $1+(W_0(A)-1)C_S/C_A=W_0(S)$ exactly, the mean error is bounded by $C(z^2+z/\sqrt{a+b})$. On $S$, $|W|\gtrsim B/(L+B)$, while $1/\sqrt{a+b}\lesssim\sqrt{\min(L,B)}$. Consequently for every point on $S$,

\[
|C_E U_E-G_E|\le C\epsilon L G_E.
\tag{2}
\]

Indeed if $B\le L$, multiply the absolute error by at most $CL/B$ and use $B\ge\log2$; if $B>L$, the relative error is at most $Cz(1+\sqrt L)$. All estimates are independent of how small $c_E$ is.

## 3. Preserve relative error through arbitrary planar chambers

Let $\Omega=B_S\setminus E$, $h=G_E|_\Omega$, and $P$ the Helmholtz solution equal to $h$ on the outer circle and zero on the walls. The deterministic planar Green-potential inequality states that $G_\Omega h\le C|\Omega|h$ pointwise for positive harmonic $h$, where $G_\Omega=(-\Delta_{\Omega,D})^{-1}$. An elementary analytic proof applies to every planar domain of finite area. Positivity and iteration give

\[
 h\le P=\sum_{j\ge0}(k^2G_\Omega)^j h\le h/(1-Ck^2|\Omega|)=(1+O(\epsilon^2))h.
\]

The small-$kS$ Dirichlet problem also has the maximum principle by the first eigenvalue of $B_S$. Testing every real projection of the complex boundary error in (2) and using $P$ as the positive comparator gives $|C_E U_E-P|\le C\epsilon L P$ throughout $\Omega$. The same inequalities hold for inward-to-the-fluid normal derivatives at each zero wall by dividing along an exterior normal ray. In particular both the full field relative to $G_E/C_E$ and its wall conormal relative to $\partial_{\nu_E}G_E/C_E$ have relative error at most $C\epsilon L$, uniformly for every incident direction. The comparison does not require a lower bound on the Hopf derivative. [Aikawa, *On the upper bounds of Green potentials*, Theorem A and analytic proof](https://www.isc.chubu.ac.jp/aikawa/research/AikawaPapers/ubgp.pdf)

## 4. The nested difference and the size of the remainder

Let $U_K^d$ and $U_D^{-\omega}$ denote the total waves for the specified directions in centered coordinates. Reciprocity and Green's identity for an outgoing solution in the exterior of $D$ with boundary value $-U_K^d$ yield

\[
-\frac{F_D-F_K}{a_k}=\int_{\partial D} U_K^d\,\partial_{\nu_D} U_D^{-\omega}\,ds.
\]

Contact between the walls causes no extra term. The trace of the $K$ field is zero where the walls coincide, and this identity only integrates on the smooth outer wall from its exterior side. The positive static integrand has exact total

\[
\int_{\partial D}G_K\,\partial_{\nu_D}G_D\,ds=2\pi\log(c_D/c_K).
\]

Apply the second Green identity outside $D$ on a growing circle, using $G_E=\log(r/c_E)+O(1/r)$ and $\partial_rG_E=1/r+O(1/r^2)$. Multiplying the two uniform estimates of §3 against this positive density proves (1). If $K$ is empty, replace $U_K^d$ on the integral by the incident exponential $1+O(\epsilon)$ and use the mass $2\pi$ of $\partial_\nu G_D$.

The order $\epsilon L$ for the **complex** relative error cannot be improved uniformly. Take an outer disk of radius $R$ and an internally tangent disk of radius $bR$, $0<b<1$ fixed, translated by $(1-b)Re$ with $e$ a unit vector. For one receiver with $(d-\omega)\cdot e\ne0$, the translated inner far field acquires the phase $1+i\epsilon(1-b)(d-\omega)\cdot e+O(\epsilon^2)$. At the origin the exact disk monopole is $2\pi/C_E+O(\epsilon^2)$ after division by $-a_k$, and the sum of all nonzero modes is $O(\epsilon^2)$ for fixed $b$. Thus the translation produces a discrepancy of size $\asymp\epsilon/L$ in the complex scaled difference, against a leading gap of size $\asymp L^{-2}$. An eccentric strict interior disk with a fixed smaller translation gives the same order. This sharpness test addresses the complex estimate; it does not assert that its real part always has a first-order translation loss.

**What worked.** The exact constant-mode cancellation fixes the shape-dependent complex denominator, and the capacity-weighted coercivity handles tiny solids. The planar Green inequality transmits relative errors through arbitrary chambers, so integration stays proportional to a potentially microscopic gap. **What failed.** Subtracting separate monopole asymptotics with absolute remainders loses the logarithmic capacity gap. A reporting circle at $S=R/\sqrt\epsilon$ with only its mean retained gives a weaker $O(\sqrt\epsilon)$ relative error. Keeping the static angular modes at the fixed circle yields the sharper order above.

## 5. Disk comparison

The [disk check](planar_ordered_capacity_disks.py) evaluates the circular partial waves through degree 23 at 480-bit Arb precision, using $R=1$, $d=(1,0)$ and $\omega=(-1,0)$. These are numerical comparisons; the theorem and sharpness follow from the arguments above. For an internally tangent eccentric disk the relative error divided by $k\log(1/k)$ tends to $2(1-b)/\log(1/b)$. At $k=10^{-14}$ this quotient was 1.44959 for $b=1/2$ (limit 1.44270), 2.00956 for $b=1-10^{-20}$ (limit 2.00000), and .03491 for $b=10^{-25}$ (limit .03474). The corresponding concentric errors were below $2.1\cdot10^{-25}$.

**What worked.** The near-equal capacity test and the extremely small inner capacity both reproduce the predicted translation term cleanly. **Limit.** The finite multipole calculations are diagnostics rather than certified bounds on the full series remainder; they are not used in the proof.

## 6. An explicit threshold for the signed lower bound

For $kR\le 10^{-3}$ put $S=.1/k$. Then

\[
-\Re\!\left[e^{-ik(d-\omega)\cdot x_0}(F_D-F_K)/a_k\right]
\ge .17\;\frac{2\pi\log(c_D/c_K)}{\log((S+R)/c_D)\log((S+R)/c_K)}.
\tag{3}
\]

The following phase-only proof of (3) does not invoke the planar Green-potential estimate. Use $A=2R$, $z=kA\le .002$, and the total field $u$ in the rescaled unit disk, with its zero extension. Normalize integrals by $1/(2\pi)$, write $G$ for the Dirichlet energy, $u_0$ for the boundary mean, and $M^2=\sum_{m\ne0}|m||u_m|^2$. On each radius integrate the derivative from 1 and apply Cauchy–Schwarz with polar weight. Integration of $2r\log(1/r)$ gives $1/2$, hence the full mass is at most $G/2+|u_0|^2+M^2$. For the plane boundary forcing $f=(\partial_r-\Lambda)I$, $|f_{\ne0}|_{H^{-1/2}}\le (2+z)z=:g$ by the angular and radial derivative bounds of the incident plane. Set $b_0=-\Re\lambda_0-z^2$, $q=1-z-z^2$. The energy identity implies

\[
b_0|u_0|^2+qM^2\le\Re(f_0\overline{u_0})+gM.
\]

The Wronskian gives $f_0=-2i/(\pi H_0(z))$. The following numerical inequalities use the elementary power series at small real argument. Let $s=z^2/4$, $l=\log(2/z)-\gamma>6.3$, $J=J_0(z)$, and $B=\sum_{m\ge1}(-1)^{m+1}(1+\cdots+1/m)s^m/(m!)^2$, where the parenthesis denotes the harmonic number $\sum_{j=1}^m1/j$. Then $H_0(z)=-(2i/\pi)X$, $X=(l+i\pi/2)J-B$. Here $1-s\le J\le1$, $|zJ'|\le3s$, $|B|\le2s$, $|zB'|\le3s$, $s\le10^{-6}$ and $sl<7\cdot10^{-6}$. Thus $f_0=1/X$ has $|\Im f_0|<.25\Re f_0$, $\Re f_0<.160$ and $1/\Re f_0<1.063l$. Since $-\lambda_0=(J-(l+i\pi/2)zJ'+zB')f_0$, it follows that $|b_0/\Re f_0-1|<.00007$. In the estimates on $B,zB'$ one can use $\sum_{j=1}^m1/j\le m$ and sum the resulting positive geometric majorants after the first term. [Bessel series](https://dlmf.nist.gov/10.8.E2)

Completing the energy square first in $M$ gives $|u_0-f_0/(2b_0)|^2\le |f_0/(2b_0)|^2+g^2/(4qb_0)$. The stated bounds imply $|u_0-J_0(z)|<1.04$. Completing in $u_0$ instead gives $M\le g/q+|f_0|/(2\sqrt{b_0q})<.22$. Consequently the nonconstant part of the *scattered* boundary trace has $H^{1/2}$ seminorm below $.222$. At $y=kS=.1$ the zero-mode transfer is at most $|H_0(.1)/H_0(.002)|<.441$ by radial modulus monotonicity. The latter evaluates to $.440714$ rounded upward in the small Bessel series or Arb. The nonconstant contribution in sup norm is at most $.222 e^{.1}\sqrt{-2\log(1-(.002/.1)^2)}<.007$, using the Hankel order recurrence in §2 and Cauchy–Schwarz. Adding the plane error $|I-1|\le .1$ proves $|U-1|<.57$ on $S$.

The Helmholtz condenser profile $P_E$ with outer value one is positive by the first eigenvalue of $B_S$. It dominates its harmonic condenser $h_E$ by the maximum principle. The same principle gives $|U/P_E-1|\le .57$ in the fluid and the corresponding disk for the normal quotient. The minimum real part of a product of two complex numbers in the disk $|z-1|\le e$, for $1/2\le e<1/\sqrt2$, is $1/2-e^2$, by first minimizing the linear functional over the second disk and then minimizing over the first circle. Here this exceeds $.17$. Finally $h_E\ge G_E/\log((S+R)/c_E)$ by the equilibrium formula, including the conormal comparison on the wall. Applying the nested identity proves (3).

**What worked.** Completing the energy square around the complex zeroth-mode forcing gives a small enough phase disk with numerical constants, even for solids of vanishing capacity. **Limit.** The threshold $10^{-3}$ is a sufficient certified value. No claim of optimality for that threshold is made.

## 7. An invariant for crossing obstacles and a nonsymmetric unmodified family

Let $D,K$ now be arbitrary soft solids inside the same disk, possibly crossing, and let $H$ be the filled union. Write $s_E=\Re(1/C_E)$ and $P_E=-\Re(e^{-ik(d-\omega)\cdot x_0}F_E/a_k)$. At sufficiently small $\epsilon$,

\[
|P_D-P_K-2\pi(s_D-s_K)|\le C\epsilon L\bigl(2s_H-s_D-s_K\bigr).
\tag{4}
\]

Use (1) twice with a common smooth outer enclosure $A$. For nested obstacles the modulus of $1/C_A-1/C_E$ is bounded by twice its real part because the argument of the product denominator is $O(1/L)$. Subtract the two signed comparisons, then take a sequence of regular outward equipotentials of the exterior Green function of $H$. They are admissible nested smooth solids with capacity tending to that of the filled union. They can be taken inside $B_{2R}(x_0)$ with arbitrarily small level; replacing $R$ by $2R$ only changes the universal constant in (4). Thus a capacity difference that dominates the union excess on the right orders even crossing shapes at one real receiver.

There is also an infinitesimal test. Let $D_t$ have real outward normal speed $v_t$ and $q_t=\partial_\nu G_{D_t}$. The exact physical Hadamard identity gives $-F'_t/a_k=\int v_t\partial_\nu U_t^d\partial_\nu U_t^{-\omega}$ in centered coordinates. The static variation is $(\log c_t)'=(2\pi)^{-1}\int v_t q_t^2$, as follows either by differentiating the exterior Green function or by pairing its boundary derivative with the equilibrium measure. Section 3 implies

\[
\left|-F'_t/a_k-C_{D_t}^{-2}\int v_t q_t^2\right|
\le C\epsilon L |C_{D_t}|^{-2}\int |v_t|q_t^2.
\]

In particular if $\int v_t q_t^2\ge\theta\int |v_t|q_t^2>0$ uniformly, then at universally small enough $\epsilon$ depending only on $\theta$ the signed receiver reading is strictly increasing throughout the path. This condition allows simultaneously growing and shrinking wall patches. It gives a Lipschitz parameter inverse whenever the static derivative is bounded below throughout the compact parameter interval.

For an explicit analytic example take the Jordan solids with exterior maps

\[
 f_t(w)=(2+t/4)w+t+\frac{1}{8w}+\frac{1+i}{32w^2},\qquad 0\le t\le1.
\]

Univalence on $|w|\ge1$ follows since the sum of the inverse-term Lipschitz constants is $1/8+\sqrt2/16<.214$ and the leading coefficient is at least two. There is no nontrivial rotation because the two nonzero inverse coefficients require simultaneous second- and third-root conditions. Reflection about a line would require both $e^{-2i\phi}/8$ and $e^{-3i\phi}(1+i)/32$ real for the same angle $\phi$, which is impossible. Each pair is nonnested: every boundary point's real coordinate increases with derivative $1+\cos(\arg w)/4\ge3/4$, so both minimum and maximum real coordinates strictly increase. The solids overlap since each contains a disk of radius $2-1/8-\sqrt2/32$ about its translation center.

The capacity equals $a=2+t/4$ and the Green conormal at $f_t(w)$ equals $1/|f_t'(w)|$. Integrating the real part of $\dot f_t(w)/(wf_t'(w))$ on the circle gives $2\pi/(4a)$ by the exterior mean value at infinity, while its absolute real part has integral at most $2\pi(5/4)/(2-.214)$. Thus the signed-speed fraction is greater than $1/7$ throughout. All these undeformed, nonsymmetric and pairwise nonnested ovals lie in $B_{3.5}(0)$. Every independently fixed incident direction and receiver gives a scalar, strictly increasing response on the entire family for sufficiently small $k$, by the just-proved universal test.

**What worked.** The two-sided control in the plane bounds the cost of wall portions moving in the undesired direction. **Limit.** A pure translation preserves logarithmic capacity and the entire forward reading, so an unrestricted rule ordering every moving family would be false.
