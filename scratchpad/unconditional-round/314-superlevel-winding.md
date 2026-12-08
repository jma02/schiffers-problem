# A last rival requires a winding loop at uniformly positive pressure

Fix one incident plane of amplitude one. Suppose a planar sound-soft obstacle fits in a disk of radius \(R\) with \(kR\le2.367\), and a distinct obstacle gives the same full complex far field. Use the one-sided \(C^{1,\mathrm{Dini}}\) class with connected exterior and unrestricted rival size and component count. Center the disk at zero, scale lengths by \(k\), and write \(U=\rho e^{i\theta}=e^{ix_1}+w\) for the native total field, with \(\theta\) locally lifted away from its zeros.

There is a shape-independent \(\epsilon_*>0\) and a bounded native nonzero chamber \(C\) with the following properties. For each \(0<\epsilon\le\epsilon_*\), one connected component \(H_\epsilon\) of \(\{x\in C:\rho(x)>\epsilon\}\) occupies more than \(4\cdot10^{-9}\) scaled area in each of two opposite caps more than \(6.20\) apart. **The windings of \(U\) along loops in this same component form either \(\mathbb Z\) or \(2\mathbb Z\).** Thus a loop in it has winding one or two. The components can be chosen nested as the pressure threshold decreases. Physical lengths and areas acquire factors \(k^{-1}\) and \(k^{-2}\), respectively. The earlier winding argument gives a loop somewhere in each bounded native chamber, with the pressure floor depending on the field. [Five-mode enclosure](231-list-two.md) · [Opposite caps](310-opposite-caps.md) · [Earlier winding-contour theorem](../winding-on-small-level-contours-and-the-finite-list.md)

## An observed ball on the connecting component

Let \(Q\) be the fixed enclosing polygon. We use \(\lambda_6(Q)>1+1/1024\) and the cap argument from the [opposite-cap proof](310-opposite-caps.md#obtaining-the-threshold-from-one-measured-field). It supplies a common threshold \(\epsilon_0\), a component \(H_{\epsilon_0}\) meeting both caps in the stated areas, and constants \(b>\epsilon_0\), \(r>0\). In detail, the two caps contain native chamber centers with \(\rho\ge2b\), after discarding a small exterior sublevel set. The ball of radius \(r\) about each such center stays in the free exterior and satisfies \(\rho\ge b\) throughout. Since it meets \(C\) and has no zero, the whole ball belongs to \(C\). The cutoff and sixth-eigenvalue estimate in that proof puts the retained balls in the same \(H_{\epsilon_0}\). Fix any one of them and, if needed, shrink its radius by a uniform factor. For lower thresholds take the component containing \(H_{\epsilon_0}\).

There are uniform constants \(E,P\) with \(\int_C\rho^2=\int_C|\nabla U|^2\le E\) and \(\int_C\rho\le P\). They follow from the exterior collar estimate below the first disk resonance and the bounded area of \(Q\). On the observed ball \(B\), the local phase is nonconstant, with
\[
             \int_B \rho^2|\nabla\theta|^2\ge t>0 .                   \tag{1}
\]
Here \(t\) can also be uniform. Translate retained balls to one fixed ball. Their fields have compact closure in \(C^1\) there, extend as compact limits on every collar strictly outside the native disk, and retain \(\rho\ge b\). Every limit is the incident traveling plane plus an outgoing field. A constant phase on the ball would make a real quadrature vanish throughout the connected free exterior. Its nondecaying incident quadrature at infinity excludes this. Compactness now gives (1). The same argument yields a uniform Gram bound. On \(B\), for any \(n\le7\) ordered frequencies \(\alpha_l\in[-1,1]\) separated by at least \(1/5\),
\[
   \int_B\rho^2\left|\sum_{l=1}^{n} c_l e^{i\alpha_l\theta}\right|^2
                         \ge \gamma\sum_l|c_l|^2,\qquad \gamma>0.      \tag{2}
\]
Indeed choose the phase lift relative to the center on this ball. The uniform gradient bound on the enlarged collar and \(\rho\ge b\) allow the ball to be shrunk so that a single argument chart works for all relative phases. Other choices of phase origins only multiply the coefficients by unit constants. In a limiting singular Gram matrix a unit combination of distinct exponentials would vanish on the range of a continuous nonconstant real phase, which contains an interval. Independence of the exponentials on an interval gives a contradiction. The separated frequency tuples, coefficient spheres and limiting fields all range over compact sets. [Exterior compactness](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar)

## How a high winding divisor would supply seven low modes

Fix \(H=H_\epsilon\), \(0<\epsilon\le\epsilon_0\). Let \(g\mathbb Z\) be the subgroup of integer windings along loops in \(H\), taking \(g=0\) for the zero subgroup. If \(g>0\), the local phases of \(U\) extend on the universal cover to a real phase whose periods are multiples of \(2\pi g\). Thus \(e^{i\alpha\theta}\) descends to a smooth function on \(H\) whenever \(\alpha g\in\mathbb Z\). If \(g=0\), a genuine real lift exists and all real frequencies are allowed. On a whole chamber the current gives exact orthogonality in the angular energy of these harmonics. On the selected pressure superlevel its error will be controlled by the cutoff. [Whole-chamber winding and spectral index](../../Schiffer_Ansh/scratchpad/chamber-directional-current.md)

On \(H\) let \(\eta=(\epsilon^{-1}-\rho^{-1})/(\epsilon^{-1}-b^{-1})\) for \(\epsilon<\rho<b\), and let \(\eta=1\) above \(b\), including at \(b\). Extend it by zero outside \(H\). Put \(e^2=\int_H\rho^2|\nabla\eta|^2\). The reciprocal cutoff estimate gives
\[
                 e^2\le P/(\epsilon^{-1}-b^{-1}).                     \tag{3}
\]
For completeness let \(\eta_0(s)\) be the scalar cutoff profile and \(G(s)=\int_0^s y^2\eta_0'(y)^2\,dy\). Testing \(-\Delta\rho=(1-|\nabla\theta|^2)\rho\) with \(G(\rho)\) on all of \(C\) bounds the integral over the entire transition strip by \(\|G\|_\infty\int_C\rho\), giving (3) on the selected component. This test vanishes through \(\rho=\epsilon\). For a finite combination \(F(\theta)\) of the allowed harmonics, \(\eta\rho F\) extended by zero belongs to \(H^1_0(H)\). In fact \((\eta-\sigma)_+\rho F\) has compact support in \(H\): its pressure stays strictly above \(\epsilon\), and the native field vanishes continuously on the boundary of the bounded chamber. On this support the phase harmonics are smooth and the cutoff is Lipschitz locally. As \(\sigma\downarrow0\) these functions converge in the form norm, since \(\rho^2|\nabla\theta|^2\le|\nabla U|^2\) and \(e<\infty\). [Reciprocal cutoff identity](310-opposite-caps.md#why-very-low-pressure-cannot-separate-two-substantial-pieces)

Write \(T_\eta=\int_H\eta^2\rho^2|\nabla\theta|^2\), so \(t\le T_\eta\le E\). For any nonzero difference \(\beta\) of allowed frequencies, the conservation law \(\operatorname{div}(\rho^2\nabla\theta)=0\) gives
\[
  \left|\int_H\eta^2\rho^2|\nabla\theta|^2 e^{i\beta\theta}\right|
   =\frac2{|\beta|}\left|\int_H \eta\rho^2 e^{i\beta\theta}\nabla\eta\cdot\nabla\theta\right|
   \le \frac{2e\sqrt E}{|\beta|}.                                    \tag{4}
\]
Use \((\eta-\sigma)_+^2e^{i\beta\theta}\) as a compactly supported weak test first, then pass to the limit using Cauchy–Schwarz. Only single-valued exponentials occur in this identity.

For \(F=\sum_l c_l e^{i\alpha_l\theta}\) with \(\sum_l|c_l|^2=1\), define \(q(f)=\int_H(|\nabla f|^2-|f|^2)\). Testing the amplitude equation by \(\rho\eta^2|F|^2\) gives
\[
 q(\eta\rho F)=\int_H\rho^2|\nabla(\eta F)|^2
                          -\int_H\eta^2\rho^2|F|^2|\nabla\theta|^2.
\]
If the frequency separation is at least \(d>0\), expansion and (4) give
\[
 q(\eta\rho F)\le T_\eta\sum_l(\alpha_l^2-1)|c_l|^2
             + n e^2+\bigl(2n+4(n-1)/d\bigr)e\sqrt E .               \tag{5}
\]
Indeed \(|F|,|F'|\le\sqrt n\) bound the two terms containing \(\nabla\eta\). The off-diagonal coefficients in \(|F'|^2-|F|^2\) have modulus at most \(2|c_l c_m|\), and \(\sum_{l\ne m}|c_l c_m|\le n-1\). The ball in (2) lies on the plateau \(\eta=1\), so the squared norm in (5) is at least \(\gamma\).

For \(g\ge3\), take the seven frequencies
\[
             0,\quad \pm\lfloor g/3\rfloor/g,\quad
             \pm\lfloor 2g/3\rfloor/g,\quad \pm1 .
\]
Their separation is at least \(1/5\) for every such \(g\), since \(g=3m+r\) with \(m\ge1\), \(0\le r\le2\), and the smallest spacing is at least \(m/g\). For \(g=0\) one may take \(0,\pm1/3,\pm2/3,\pm1\). The diagonal contribution in (5) is nonpositive. Choose \(\epsilon_*\le\epsilon_0\) so small that the upper bound from (3) gives \(7e^2+134e\sqrt E<\gamma/1024\) for all \(\epsilon\le\epsilon_*\). There would then be seven independent Dirichlet trials in \(Q\) whose span has Rayleigh quotient below \(1+1/1024\). This contradicts the verified sixth eigenvalue. Complex Dirichlet min–max counts the same multiplicities as the real Laplacian. Hence \(g=1\) or \(g=2\).

In particular a simple loop with some nonzero winding lies in \(H_{\epsilon_*}\): approximate a winding loop within this open set by a polygon and split at its crossings. At every regular pressure level \(0<s<\epsilon_*\), the component of \(\{\rho>s\}\) containing that loop and the two cap patches has a winding level contour on each side of the loop. Apply Stokes' theorem to the closed phase differential on the two portions cut off by the loop inside the closed superlevel component. Its oriented integral on the loop is nonzero, so each portion has a boundary level curve with nonzero winding. [Winding on level contours](../winding-on-small-level-contours-and-the-finite-list.md)

## Slitting the observed exterior along a phase ray

There is a further measured test for the case \(g=2\). Let \(P\) be any open component of the [exterior mask](310-opposite-caps.md#a-test-on-the-measured-exterior) proposed to contain \(H_\epsilon\). Fix a phase \(s\). Remove any finite union \(\Gamma_s\) of compact measured exterior arcs on which \(U/|U|=e^{is}\). Only the exterior part of the arcs, where the measured continuation is known, is needed. For a double cover take the five frequencies \(0,\pm1/2,\pm1\) and choose a phase lift modulo \(4\pi\) on \(H_\epsilon\). Each of the three real profiles
\[
        1-\cos(\theta-s),\qquad \sin(\theta-s),\qquad
                          \sin((\theta-s)/2)
\]
vanishes on \(\Gamma_s\) for either value of the lifted half-phase. Multiplied by \(\eta\rho\), their extensions belong to \(H^1_0(P\setminus\Gamma_s)\). The cutoff approximants above are continuous, compactly supported in \(H_\epsilon\subset P\), and vanish on the compact slit. The quasi-everywhere characterization of the Dirichlet space gives membership there before passage to the form-norm limit. In particular the test does not require a global choice of sheet on the measured exterior.

Set \(A_5=5e^2+42e\sqrt E\), using (3) for an upper bound on \(e\). The norm bound (2), positive margin (1), and (5) imply
\[
          \lambda_3(P\setminus\Gamma_s)\le1+A_5/\gamma .
\]
If \(A_5<2t/3\), then also
\[
          \lambda_2(P\setminus\Gamma_s)
              \le1-\frac{2t/3-A_5}{5E}.
\]
For the second inequality retain the first and third profiles. In their span the diagonal sum in (5) is at most \(-2/3\) after normalizing the five coefficient squares to sum to one. For a real combination with amplitudes \(x,y\), its unnormalized diagonal sum is \(-x^2-3y^2/8\), while its coefficient norm squared is \(3x^2/2+y^2/2\). Use \(T_\eta\ge t\) and \(\|\eta\rho F\|^2\le5E\) for the negative quotient estimate. All constants used here may be obtained from the measured exterior field, its exterior bound for the chamber energy, and the retained ball. If the ball is unknown, use worst-case bounds over the retained centers as in the cap proof. If several mask components can contain both caps, test each proposed component.

Violating either slit bound excludes even winding on the proposed component. The surviving possibility has a winding-one loop above the given pressure threshold. The universal argument still allows either winding subgroup, and the slit test by itself can leave a winding-one rival. The explicit size-only one-wave uniqueness radius remains \(2.3005/k\). [Uniqueness certificate](304-native-radius.md)

## Two distinct measured exterior components of each sign

Decrease the common \(\epsilon_*\) if necessary. Suppose \(H=H_\epsilon\) has even winding and fix any phase \(s\). In the measured exterior \(|x|>2.367\), **each of the two open sets**
\[
       \{\rho>\epsilon,\ \operatorname{Im}(e^{-is}U)>0\},
       \qquad \{\rho>\epsilon,\ \operatorname{Im}(e^{-is}U)<0\}
\]
**has at least two distinct bounded connected components meeting \(H\).** The assertion remains true using only \(|x|>2.38\). Both signs are tested at the same pressure threshold and for the same \(s\). Connectivity is tested within the measured exterior and above the pressure threshold.

To see this put \(\phi=\theta-s\) modulo \(4\pi\) on \(H\), choosing either sheet. Let \(S_j=\{x\in H:j\pi<\phi(x)<(j+1)\pi\}\), \(0\le j<4\), using the four successive intervals on that circle. Define \(f_j=\eta\rho\sin\phi\) on \(S_j\) and zero elsewhere. The truncated sine profile is Lipschitz on the circle and vanishes at the sector ends. The cutoff argument above gives \(f_j\in H^1_0(H)\). In the equation for the single true quadrature \(W=\operatorname{Im}(e^{-is}U)\), test with \(\eta^2 W\mathbf 1_{S_j}\), admissible for the same reason. The usual cutoff identity then gives
\[
             q(f_j)=\int_{S_j}\rho^2\sin^2\phi\,|\nabla\eta|^2\le e^2.   \tag{6}
\]
The original observed ball need not meet all four sectors. We next obtain a uniform lower bound on every \(\|f_j\|_2^2\).

Let \(d>0\) be at most \(\min(1/8,t/(4096\pi E))\). On the lifted circle take the interval \(I_j=(j\pi+d,j\pi+2d)\). The periodic primitive of \(\mathbf 1_{I_j}-d/(4\pi)\) can be chosen with supremum norm at most \(d\). Use that primitive of \(\phi\), multiplied by \(\eta^2\), as a test in the current conservation law, just as in (4). Its slope is bounded and its two exceptional phase levels have area zero by local analyticity and phase nonconstancy. For \(e\le t/(16\pi\sqrt E)\) this gives
\[
  \mu_j:=\int_{\phi\in I_j}\eta^2\rho^2|\nabla\theta|^2
               \ge \frac{dT_\eta}{4\pi}-2de\sqrt E
               \ge \frac{dt}{8\pi}.
\]
On that interval \(|\cos\phi|\ge1/2\) and \(|\sin\phi|\le2d\). Differentiating \(f_j\) there and using \(\int_C|\nabla\rho|^2\le E\) gives
\[
  \|\nabla f_j\|_2\ge \tfrac12\sqrt{\mu_j}-2d(\sqrt E+e)
                \ge \tfrac14\sqrt{dt/(8\pi)} ,
\]
where the last step uses \(e\le\sqrt E\) and the choice of \(d\). By (6), if \(e^2\le dt/(256\pi)\), each \(\|f_j\|_2^2\) is at least \(m_0=dt/(256\pi)>0\). All these smallness conditions follow from (3) at a uniform threshold independent of \(s\).

The four disjoint trials now have Rayleigh quotients at most \(1+e^2/m_0\). In particular any compact measured slit \(\Gamma\) on the full real phase line \(\operatorname{Im}(e^{-is}U)=0\) satisfies \(\lambda_4(P\setminus\Gamma)\le1+e^2/m_0\) for a mask component containing \(H\), by the same zero-trace argument used for one ray. Faber–Krahn on each \(S_j\), or symmetric decreasing rearrangement of \(|f_j|\), gives
\[
                |S_j|\ge \frac{\pi j_{0,1}^2}{1+e^2/m_0}.
\]
Since \(2.38<j_{0,1}\), the uniform threshold can be chosen so that this exceeds \(\pi(2.38)^2\) by a fixed positive amount. Each of the four sectors therefore has positive area in the measured exterior beyond that radius. This lower bound applies to the whole sector there, which may have several components.

Finally choose one exterior point from each sector. A path from such a point in either measured sign set at pressure above \(\epsilon\) stays in the native superlevel component \(H\), because every point outside the true disk is in the native fluid. Its continuous lifted phase stays in the same one of the four intervals until it meets a zero of the selected real quadrature. The two positive sectors therefore give different measured positive components, and the two negative sectors give different measured negative components. Each component is contained in the bounded set \(H\). Thus finding even one \(s\) with fewer than two bounded measured components of either sign excludes the double-cover alternative. Paths allowed to pass below \(\epsilon\) can connect components that this test distinguishes.
