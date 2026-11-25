# An axial prolate soft radius from one strictly monotone receiver magnitude

Fix \(c=kf>0\), a three-dimensional prolate focal segment, and either axial incident plane wave. There exist two consecutive zonal degrees \(n,n+1\) such that the magnitude of the *single calibrated difference* \(|T_n-T_{n+1}|\) increases strictly through \((0,1)\) as the soft semimajor radius increases from the focal segment to infinity. The same conclusion holds in dimension four. This strengthens the one-complex-scalar axial construction: its modulus alone suffices. The same selected pair for hard walls has a finite zero in its difference magnitude and fails this monotonicity test.

## Finding an adjacent pair with ordered Cauchy data

Write \(\alpha=(D-1)/2\), \(p=z^2-c^2\), \(R_j=J_j+iY_j\) for the outgoing zonal radial solution in the dimensional normalization of [the hyperspheroidal derivation](prolate-hyperspheroids.md). Its flux is \(p^\alpha\Im(\bar R_jR_j')=1\), and
\[
 (p^\alpha R_j')'=(\lambda_j-z^2)p^{\alpha-1}R_j.
\]
The [three-dimensional signed-tail proof](prolate-two-axial-modes-all-focal-parameters.md) and its [first weighted derivative](prolate-two-axial-modes-unknown-wall.md) give a fixed \(b>c\) and the following facts for all sufficiently large \(j\): \(H_j=p^\alpha|R_j|^2\ge1/2\), \(H'_j<0\) on \(z\ge b\), and \(H_{j+1}>H_j\) there. The regular solution \(J_j\) is positive and increasing on \(c<z\le b+1\) by its regular focal condition, positive sign, and the displayed forbidden-region equation. On \([b,b+1]\) its values and first derivatives are \(O(e^{-\gamma j\log j})\). The value estimate is exactly the native angular projection argument of that proof, uniform on this compact interval. Differentiating \(e^{\pm iz\eta}\) merely inserts the bounded linear factor \(\pm i\eta\), retaining the same Taylor-polynomial bound for the high angular tail. The conventional irregular part \(Y_j\) is negative there by the continuous focal-parameter homotopy in that proof. Write \(W_j=-Y_j>0\). Since \((|R_j|^2)'=p^{-\alpha}(H_j'-2\alpha zH_j/p)<0\) and \(J_jJ_j'>0\), we have \(W_j'<0\) throughout \([b,b+1]\).

There are constants \(C_1,C_2>0\) independent of \(j\) such that
\[
 C_1jW_j(b)\le -W_j'(b)\le C_2jW_j(b).
\]
For a direct comparison set \(x=\int_z^{b+1}p(r)^{-\alpha}\,dr\), so \(x=0\) at \(b+1\), and put \(u(x)=W_j(z)\). Then \(u>0\), \(u_x>0\), and \(u_{xx}=Q_j(x)u\) with \(Q_j=(\lambda_j-z^2)p^{2\alpha-1}\) between \(a_1^2j^2\) and \(a_2^2j^2\) for constants \(a_1,a_2>0\) on the fixed interval. At the positive fixed length \(L=x(b)\), comparison for \((u_x/u)'=Q_j-(u_x/u)^2\) between the constant-coefficient flows with initial ratios zero and infinity gives
\[
 a_1j\tanh(a_1j L)\le u_x(L)/u(L)\le a_2j\coth(a_2j L).
\]
The upper bound follows also by first taking any finite larger initial ratio and passing to infinity. Multiplication by \(p(b)^{-\alpha}\) gives the claim.

The flux Wronskian at \(b\), the tiny \(J_j,J'_j\), and the upper logarithmic derivative bound imply \(W_j(b)\ge e^{\gamma' j\log j}\) for some \(\gamma'>0\) and all large \(j\). Hence, for every fixed \(A>1\), infinitely many \(n\) have \(W_{n+1}(b)>A W_n(b)\), or the values could grow only exponentially. Choose \(A\) large compared with \(C_2/C_1\) and take one of these arbitrarily high pairs. The two derivative bounds then imply simultaneously
\[
 W_{n+1}(b)>2|R_n(b)|,\qquad -W_{n+1}'(b)>2|R_n'(b)|.
\]
Both regular terms are negligible here. This choice need depend only on the given focal parameter and the known radial functions.

## Propagation to the focal segment and the recovered scalar

Continue \(x\) above toward the focal segment. On any compact core subinterval \(c<z\le b\), the real system \((u,u_x)'=(u_x,Q_j u)\) has nonnegative coefficients and \(0<Q_n<Q_{n+1}\). Picard comparison, starting at \(b\), therefore gives
\[
 W_{n+1}(z)>2|R_n(z)|,\qquad -W_{n+1}'(z)>2|R_n'(z)|
 \quad(c<z\le b).
\]
Indeed the absolute values of the low complex solution and its flux are bounded by the real positive system with their absolute initial data. The higher real system begins strictly above twice those data and has the larger coefficient throughout. Each compact interval stays clear of the focal singularity; its constants need not be uniform as its lower endpoint decreases. We conclude \(H_{n+1}>H_n\) on the entire core and hence on all \(z>c\) by the outer comparison.

The outgoing relative phase \(G=\arg R_n-\arg R_{n+1}\) has \(G'=1/H_n-1/H_{n+1}>0\). Its endpoint lift increases from zero to \(\pi/2\) by the signed-tail winding proof; both outgoing solutions approach the same negative imaginary argument at the focal segment and the homotopy to round Hankel functions fixes the lift at infinity. Therefore \(|T_n^D-T_{n+1}^D|=\sin G\) is globally strictly increasing. The receiver is the two calibrated angular weights coherently subtracted before taking magnitude. The pair selection argument does not give a uniform lower bound on the absolute uncalibrated far-field coefficients.

## Four-dimensional axial case

For \(D=4\), the transformed potential is \(A/p-3c^2/(4p^2)\), \(A=\lambda-c^2+3/4\) and \(j(j+2)\le\lambda_j\le j(j+2)+c^2\). In the signed-tail proof the negative Laplace convolution coefficient decreases in absolute value from one to \(3/4\); the positive interval \(0<s<T_j\) with \(T_j\asymp j^2\), the absolute Jost majorant \(e^{Cj^2/z}\), and the strict \(H_j'<0\), \(H_{j+1}>H_j\) on \(z\ge b\) follow with the same estimates after increasing the fixed \(b\). The native angular compact-interval bound remains superfactorial and is uniform also for the derivative. In the zonal degree basis on \(S^3\) the pole evaluation of the normalized round degree \(l\) is \((l+1)/\sqrt{|S^3|}\) by the addition formula, since the eigenspace dimension is \((l+1)^2\). Thus the pole value of the spheroidal mode is bounded below by a fixed positive multiple of \(j\) at large \(j\): the off-degree error is at most
\[
 C_{c_*}\left(\sum_{l\ne j}\frac{(l+1)^2}{(l(l+2)-\lambda_j)^2}\right)^{1/2}=O_{c_*}(1).
\]
For \(l\le2j\) bound the squared denominator by \(c j^2(l-j)^2\) from below, and beyond \(2j\) sum \(O(l^{-2})\). The remaining large-degree projection uses only the degree-two angular coupling of \(c^2\eta^2\) and the factorial Taylor remainder of the native exponential. These steps give the value, its derivative, and the sign of \(Y_j(b)\) under the continuous homotopy exactly as in dimension three. At \(z=c\) the regular solution is finite nonzero while the irregular solution diverges like \((z-c)^{-1/2}\); the latter sign, fixed at \(b\), persists to the focal segment by the same positive backward system. The signed tail fixes the far winding by continuity in \(c\) on \([b,\infty)\), with \(H_j\ge1/2\) there, and the round Bessel-order recurrence fixes the lift there to \(\pi/2\). This proves the four-dimensional axial soft result. The two-mode unknown-label shell argument transfers too: the established signed bounds on the tail include \(-H'_{n+1}>-H'_n>0\); on the core \((p^\alpha(|R_j|^2)')'=2p^\alpha|R_j'|^2+2(\lambda_j-z^2)p^{\alpha-1}|R_j|^2>0\), giving the same strictly positive endpoint-shift margin as in the [hard axial comparison](prolate-two-axial-modes-unknown-wall.md). Alternatively the direct core hard comparison below puts \(G_H\) strictly between \(-\pi/2\) and zero there since \(G>0\), \(\pi/2<\delta_j<\pi\); on the tail the ordered shifts and \(0<G<\pi/2\) give \(-\pi/2<G_H<\pi/2\).

## Failure control for a hard difference magnitude

For the chosen high pair the derivative-phase velocity is
\[
 (\arg R_j')'=\frac{z^2-\lambda_j}{p^{\alpha+1}|R_j'|^2}.
\]
On the fixed core the ratio \((\lambda_{n+1}-z^2)/(\lambda_n-z^2)\) is less than 4 for all sufficiently large \(n\). Therefore the propagated factor two lower bound for the higher derivative gives \(G_H'=(\arg R_n'-\arg R_{n+1}')'<0\) there. Both focal phase shifts \(\delta_j=\arg(R_j'/R_j)\in(0,\pi)\) tend to \(\pi\) by the irregular focal asymptotic (logarithmic for \(D=3\) and power law for \(D=4\)). Thus the lift of \(G_H=G+\delta_n-\delta_{n+1}\) decreases from zero on that core. At infinity it tends to \(\pi/2\). It has a finite zero, so the hard scalar magnitude \(|T_n^N-T_{n+1}^N|=|\sin G_H|\) takes some positive values at least twice. The two separate complex hard readings still distinguish the radius.

**What worked.** Superfactorial growth of the irregular field at one fixed intermediate surface forces some adjacent orders to differ by an arbitrarily large factor. A short regular annular strip controls the logarithmic derivative with matching order in the angular degree. Those two facts allow the ordered real Cauchy data to dominate the lower complex solution all the way to the focal set.

**What failed.** Large individual irregular amplitudes alone give no ordering of an arbitrarily preselected adjacent pair. The proof makes a deterministic choice from the known radial functions. The hard wall derivative phases reverse their relative order in the core, producing an exact failure of this particular magnitude-only measurement.
