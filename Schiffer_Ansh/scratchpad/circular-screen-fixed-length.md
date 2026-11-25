# Circular screens of every prescribed length at every prescribed wave

For any \(L>0\), \(k>0\) and incident direction, there are circular arcs **of exactly length \(L\)** whose nonzero scattering exterior is connected and every sufficiently Hausdorff-near connected smooth solid is identified against all admissible planar sound-soft rivals. One may take arbitrarily small positive angular gaps in almost complete circles. The nonresonant case is [experiment 6 of the aperture proof](circular-screen-aperture.md). Here we prove the missing case where \(\kappa_0=kL/(2\pi)\) is a unit disk Dirichlet eigenfrequency. The radius is \(a_\epsilon=L/(2\pi-2\epsilon)\), so in normalized unit-radius coordinates the actual wave number is

\[
\kappa=\kappa_0/(1-\epsilon/\pi),\qquad h=\kappa-\kappa_0\asymp\epsilon>0 .
\]

Let \(m\ge0\) be the unique order with \(J_m(\kappa_0)=0\). Choose a gap center with \(\Im(q'_0/q_0)\ne0\) for the limiting disk current; here \(q_0\) denotes its value and \(q'_0\) its angular derivative. Such centers omit only finitely many angles. Rotate to center the gap at zero. All current derivatives for the *actual* disk at \(\kappa\) converge to those at \(\kappa_0\).

## Experiment 1. Keep the detuned multiplier and the trace phases separate

Use the aperture trace \(g\) and its moments \(M_j\) as in the main proof. In the \(m\)-th angular mode the interior DtN multiplier is \(O(1/\epsilon)\); all other modes obey the earlier bounds uniformly in this compact frequency range. After restricting both source and test functions to the aperture, the troublesome finite-rank term has \(L^2(I)\) operator norm at most \(C\): the restricted sine and cosine each have squared norm \(O(\epsilon)\). Thus the inverse of the full compressed multiplier differs from \(T=(2|D|)^{-1}_{I}\) in \(L^2(I)\) operator norm by \(O(\epsilon^2)\), with \(T\) of norm \(O(\epsilon)\). Parity is preserved. The even and odd moment estimates using this relative \(O(\epsilon)\) error give

\[
M_0=q_0 a_\epsilon(1+o(1)),\quad
M_1/M_0=(b_\epsilon/a_\epsilon)(q'_0/q_0)+o(\epsilon^2),\quad
\Im(M_2/M_0)=o(\epsilon^2),
\]

where \(a_\epsilon=\int 1T1\asymp\epsilon^2,\ b_\epsilon=\int\theta T\theta\asymp\epsilon^4\). For the last assertion one can also use the pointwise sector estimate below. Compactness of the nearby current guarantees uniform Taylor remainders.

In fact \(\Re(g/M_0)>0\) on the entire aperture and \(|\Im(g/M_0)|\le C\epsilon\,\Re(g/M_0)\). For this estimate rotate first by the phase of the *actual* \(q(0;\kappa)\). In the equation \(2|D|g=q-B_{\rm bd}g-\delta_\epsilon\Pi_m g\) the bounded remainder is \(O(\epsilon^{3/2})\) in sup norm from the solution \(L^2\) bound. The singular coefficient is \(O(1/\epsilon)\) but \(\|\Pi_mg\|_\infty\le C\|g\|_1=O(\epsilon^2)\), so the total right side divided by \(q(0;\kappa)\) has real part bounded below and imaginary modulus \(O(\epsilon)\). Comparison for the positive \(T\) transfers this sector to the trace. Its real part is strictly positive in the open gap: it is smooth there and its singular integral at a zero minimum could not be strictly positive. Division by \(M_0\) retains the sector estimate. In particular \(\int_I|g/M_0|\le C\).

The interior field is

\[
U=V(r)W(\theta)+P_{\rm reg,\epsilon}g,\qquad
V(r)=J_m(\kappa r)/J_m(\kappa),\quad W=\Pi_m g.
\]

Here \(P_{\rm reg,\epsilon}\) omits order \(m\); its interior kernels and all compact derivatives tend to those of the regular operator \(P\) at \(\kappa_0\). For \(m>0\) write \(W=A\cos m\theta+B\sin m\theta\). Then \(A/M_0=\pi^{-1}(1+O(\epsilon^2))\) with imaginary part \(o(\epsilon^2)\), and \(B/M_0=(m/\pi)(M_1/M_0)+o(\epsilon^2)\). The real-linear coordinate functionals \(l_1,l_2\) in the complex basis \(A,B\) are therefore defined. Taylor expansion of the regular Poisson kernel in source angle gives

\[
l_1(P_{\rm reg,\epsilon}g)\longrightarrow \pi P(z,0),\qquad
l_2(P_{\rm reg,\epsilon}g)\longrightarrow (\pi/m)\partial_\phi P(z,0).
\]

For example divide the expansions of \(A,B,P_{\rm reg,\epsilon}g\) first by \(M_0\); their imaginary parts to order \(b_\epsilon/a_\epsilon\) arise only from \(M_1/M_0\), with a nonzero imaginary coefficient. The Taylor remainder is \(O(\epsilon^3)\). The even second moment is real to \(o(\epsilon^2)\), so neither coordinate receives a spurious order-one term.

Off the finite nodal rings of \(J_m(\kappa_0r)\) and the origin, the vector \(h(l_1(U),l_2(U))\) has a nowhere-zero limit. On each ring the combination \(\sin(m\theta)l_1(U)-\cos(m\theta)l_2(U)\) cancels the resonant term **exactly**. Its limit is not identically zero there. Otherwise \(\cos(m\theta)P_\theta+m\sin(m\theta)P=0\), since \(\partial_\phi P=-P_\theta\); locally \(P\) would be a constant multiple of \(\cos(m\theta)\) on this ring and hence globally so by analyticity, impossible by the nonzero high modes. Choose one radial crossing angle per ring where this limit is nonzero. For \(m=0\), \(W=M_0/(2\pi)\), and \((a_\epsilon/b_\epsilon)\Im(U/M_0)\to\Im(q'_0/q_0)\partial_\phi P\) serves as the crossing test while \(h\Re(U/M_0)\) controls the complementary annuli.

**What worked.** Compressing the finite-rank large symbol to the small support restores the original trace moment hierarchy. Its large radial term cancels in a real combination even though the term changes sign inside the disk.

## Experiment 2. Traverse the intermediate scale between the gap and the chamber

Write \(s=1-r\). Inside, follow the short slanted path \(\theta=\gamma s\) with fixed real \(\gamma\ne0\). Separate the ordinary real Laplace Poisson kernel \(P_L=(1-r^2)/(2\pi|1-re^{i(\theta-\phi)}|^2)\). Then

\[
U/M_0=(V-r^m)W/M_0+P_L(g/M_0)+E(g/M_0),
\]

where the remainder \(E\) has real kernel bounded by \(C s(1+|\log|1-re^{i(\theta-\phi)}||)\), uniformly near the boundary. Indeed the \(m\) term of \(E\) is zero, while the other large modes have exactly the differentiated Bessel expansion of the main aperture note. Finitely many regular modes differ from their Laplace terms by \(O(s)\). Thus this remainder kernel is arbitrarily small relative to \(P_L\) throughout a sufficiently small fixed boundary neighborhood where both angles remain close to zero. Also \(V-r^m\) equals zero at \(r=1\) and has derivative of magnitude at most \(C/\epsilon\) on that neighborhood.

For \(0<s<c\sqrt\epsilon\), the real Poisson contribution is at least \(c_1s/(s^2+\epsilon^2)\), by positivity of \(\Re(g/M_0)\), its integral one, and \(|\theta-\phi|\le|\gamma|s+\epsilon\). This controls \(E\) and dominates the \(O(s/\epsilon)\) modal correction for a sufficiently small **fixed** \(c>0\) and all sufficiently small \(\epsilon\). Thus \(\Re(U/M_0)>0\). At the aperture center use the strict positivity of the trace from experiment 1. Outside the circle the normal path at \(\theta=0\) similarly stays nonzero for small outward distance. Its disk background divided by \(q(0;\kappa)\) has positive real part. The exterior Poisson kernel has the Laplace positive leading part and error bounded by \(C(r-1)(1+|\log|1-r^{-1}e^{i(\theta-\phi)}||)\), now possibly complex. This follows by the identical differentiated expansion for \(H_n^{(1)}(\kappa r)/H_n^{(1)}(\kappa)\); its main correction is \(r^{-n}\kappa^2(r^2-1)/(4n)\). The positive sector for \(g/q(0;\kappa)\) controls that error.

For \(M\sqrt\epsilon<s<\eta\), with \(M\) fixed large and \(\eta>0\) fixed small, the modal contribution instead has strictly negative real part of magnitude at least \(c_2s/\epsilon\). Indeed \(V-r^m\le-c_3s/\epsilon\) there by Taylor expansion about the simple Bessel zero and the positive detuning \(h\), while \(\Re(W/M_0)\) stays positive near \(\theta=0\). The other terms are bounded by \(C/s\). This covers the chamber side.

In the remaining compact ratio interval \(c\sqrt\epsilon\le s\le M\sqrt\epsilon\), divide by \(W(\theta)\), which is nonzero here. The modal term is real. Calculate

\[
\Im[P_L(g/M_0)]=\Im(M_1/M_0)\,\partial_\phi P_L(r,\theta,0)
                         +O(\epsilon^3/s^3).
\]

The zeroth imaginary moment vanishes and \(\int \phi^2|\Im(g/M_0)|\le C\epsilon^3\); second derivatives of \(P_L\) are \(O(s^{-3})\). At \(\theta=\gamma s\) the source derivative has fixed sign and absolute value comparable to \(s^{-2}\), by the explicit kernel. The leading term therefore has fixed sign and magnitude at least \(c_{\gamma,c,M}\epsilon\). The error is \(O(\epsilon^{3/2})\). The real kernel of \(E\) gives imaginary contribution \(O(\epsilon s[1+|\log s|])=o(\epsilon)\). Finally

\[
|\Im(W/M_0)|\le C(\epsilon^3+s\epsilon^2).
\]

For \(m>0\), subtract 1 from the cosine in the even source coefficient, whose zeroth imaginary moment is zero, and use the sector estimate. The odd angular coefficient is \(O(\epsilon^2)\) in imaginary part and multiplies \(\sin(m\theta)=O(s)\). For \(m=0\) the estimate is immediate. Changing the normalization from \(M_0\) to \(W\) hence changes the imaginary residual, up to a real factor bounded above and below, by at most \(C(\epsilon^3+s\epsilon^2)/s=o(\epsilon)\). Thus \(\Im(U/W)\ne0\) throughout the transition.

These three ranges join the interior annular paths across the small opening to the limiting disk's nonzero exterior. The measure-zero exceptional set, uniform far decay, Faber–Krahn and fixed-screen Mosco arguments in [the main proof](circular-screen-aperture.md) now apply. Returning to physical coordinates preserves all access and uniqueness statements and gives exactly the requested arclength.

**What worked.** In the detuning regime the real part changes sign at a depth comparable to the square root of the angular opening. A slanted approach keeps the source-angle derivative of the Laplace Poisson kernel at one sign there; a purely normal approach would lose that derivative. **Where it stops.** This proves the specified linear detuning needed to prescribe arclength. It does not give all aperture sizes or a uniform neighborhood over unbounded frequencies for one fixed arc.
