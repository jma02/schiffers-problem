# One complete far-field pattern and any finite set of additional far-field values

## Result and quantifiers

Consider sound-soft scattering in the plane. Fix \(k>0\), any **two distinct** directions \(d_1,d_2\) (opposite directions are allowed), a finite set \(E\subset S^1\) of observation directions and \(\epsilon>0\). There exist two different bounded open obstacles \(D_K=A\cup K\), \(D_W=A\cup W\), with real-analytic boundaries and connected exteriors. The domains \(K\Subset W\) are strictly convex. The auxiliary set \(A\) is a finite union of disks with pairwise disjoint closures, disjoint also from \(\overline W\). Write

\[
 F(\hat x,d)=u_\infty^{D_K}(\hat x,d)-u_\infty^{D_W}(\hat x,d).
\]

Then

\[
 \begin{aligned}
 F(\hat x,d_1)&=0 &&(\hat x\in S^1),\\
 F(\hat x,d_2)&=0 &&(\hat x\in E),\\
 0<\|F(\cdot,d_2)\|_\infty&<\epsilon .
 \end{aligned} \tag{1}
\]

In fact, given any finite list of additional distinct incidences different from \(d_1\), one can impose the same zero constraints and small uniform errors simultaneously, with a nonzero error somewhere for each added incidence. The enclosing radius is not bounded. The auxiliary disks may all be placed beyond any prescribed distance and their total perimeter made arbitrarily small.

The changed material stays macroscopic. For each fixed pair and finite list, as \(\epsilon\downarrow0\) the central pieces can approach fixed concentric disks with radii \(a/k,b/k\), \(b-a>2\pi\). For the first two incidences the four real and imaginary parts of the smaller obstacle's total fields stay uniformly linearly independent on a fixed closed subannulus of the difference region. More precisely, the least eigenvalue of their real \(L^2\) Gram matrix there has a strictly positive lower bound. Both waves reach the changing component.

This is a counterexample to uniqueness from one complete column supplemented by finitely many preassigned point samples, **not** to the question with two complete columns. The construction below proves strict nonidentity in the last line of (1).

## 1. A reference annulus for two different angular orders

Scale to \(k=1\). Let \(J_n,Y_n\) be the Bessel functions of the first and second kind and \(H_n=J_n+iY_n\). Set
\[
 \phi_n=J_{|n|}(r)e^{in\theta},\qquad \psi_n=H_{|n|}(r)e^{in\theta}.
\]
Every \(\phi_n\) is a superposition of plane waves with a smooth density by the Fourier expansion of a plane wave. Denote by \(S_Dp\) the outgoing correction for a regular input \(p\) on a neighborhood of a smooth Dirichlet obstacle \(D\). On the disk of radius \(t\) this is
\[
 S_{B_t}\phi_n=s_{|n|}(t)\psi_n,\qquad s_m(t)=-J_m(t)/H_m(t).
\]

We choose \(a,b\) so \(s_m(a)=s_m(b)\) at both \(m=1\) and \(m=20\). Here is the argument, also used in the [annulus experiment](two-prescribed-annulus.md). Let \(\lambda_{m,l}(a,b)\) be the \(l\)-th Dirichlet eigenvalue of
\[
              -\partial_r^2+(m^2-1/4)r^{-2}\quad (a<r<b).
\]
The substitution is the radial amplitude times \(\sqrt r\). For \(a\ge10\) choose the unique \(b(a)\) giving \(\lambda_{1,2}=1\). Strict interval monotonicity, continuity under affine rescaling and comparison with constant potentials give existence, continuity and
\[
       2\pi<b-a\le 2\pi(1-3/(4a^2))^{-1/2}<7.
\]
At \(a=10\), \(\lambda_{20,1}\ge (400-1/4)/17^2>1\). As \(a\to\infty\), \(\lambda_{20,1}\to 1/4\). At a crossing we therefore have both modes. For \(m=1,20\), choose real \(c_m,t_m\) with \(c_m^2+t_m^2=1\) so
\[
 Z_m=c_m J_m+t_mY_m,\qquad Z_m(a)=Z_m(b)=0.
\]
The zeros are simple by uniqueness of the radial equation. Put \(p^{(m)}=(c_m+i t_m)\phi_m\). The common outgoing correction for this input is \(-i t_m\psi_m\), so its total field is \(Z_m e^{im\theta}\). In particular the four real components from the two orders are independent on any nonempty open subannulus. Define
\[
 \Delta=S_{B_a}-S_{B_b},\qquad \delta_l=s_l(a)-s_l(b).
\]
Thus \(\Delta p^{(1)}=\Delta p^{(20)}=0\). Conversely \(\delta_l\ne0\) for every integer \(l>b\): equality would yield a nonzero radial Dirichlet solution at 1, whereas the radial energy in measure \(r\,dr\) is bounded below by \(l^2/b^2>1\) times its squared norm.

## 2. The first column and its perturbed walls

We use the local proposition in [the planar construction, Section 2](https://github.com/jma02/schiffers-problem/blob/e24dac2bc77ce711866ba834196bbd9a941d4d8b/counterexample/one_wave_construction.tex), with one elementary extension. The two chosen zeros need not be consecutive and the coefficient of \(J_1\) may vanish. We give the changes here so the extension does not depend on any assertion about the other angular order.

For some sufficiently large \(L>b\), let \(X\) be the space of continuous functions on \(\overline B_L\) solving \((\Delta_x+1)p=0\) in \(B_L\), with the uniform norm. Near \(p^{(1)}\), there are \(K(p),W(p)\) close to the two disks in \(C^2\), with a common outgoing correction \(w(p)\) outside \(W(p)\). The maps of the two walls and the exterior Cauchy data on any fixed larger circle vary continuously, in fact locally Lipschitz. They take the reference values at \(p^{(1)}\).

In the cited proof replace the reference radial function by \(Z_1\). The graph equation \(\Re(u/z)=0\) with \(z=x_1+i x_2\) still has derivative \(Z'_1(j)/2\ne0\) in the scalar chart \(r=j\sqrt{1+s}\) at \(j=a,b\). Its second equation \(\Im(u/z)=0\) still vanishes identically at the reference before graph substitution. For any \(0<h<a\) use outgoing coefficients \(C_m\) multiplying \(\psi_m/H_{|m|}(h)\). Allow \(C_1\) to vary from its reference value by
\[
                    i\,x H_1(h)/H_1(a),\qquad x\in\mathbb R .
\]
Then the derivative of the inner constant equation is \(x/a\). For order \(-n\), \(n\ge1\), the two rows in the variables \(C_{1-n},\overline{C_{1+n}}\) are unchanged:
\[
 \frac{(j/h)^n}{2ij}
 \left(\frac{H_{n-1}(j)}{H_{n-1}(h)},\
       -\overline{\frac{H_{n+1}(j)}{H_{n+1}(h)}}\right),
          \qquad j=a,b.
\]
Their inverses are uniformly bounded by the strict Hankel ratio comparison and large-order limit in the cited proof. Neither uses consecutiveness. The analytic estimates use only \(h<j\), \(j<\ell_j<j^2/h\) and \(L\) large enough for both continued annuli. The imaginary part of Green's identity fixes the remaining outer constant because \(2\pi b^2 Z'_1(b)\ne0\). Additional zeros strictly between the two circles do not affect Green's identity. This supplies precisely the local assertion above.

Fix \(b<r_0<L\). Use outgoing solutions \(v\) outside \(\overline B_{r_0}\) with norm given by the sum of the sup norms of value and exterior radial derivative on \(\partial B_{r_0}\). The closure of smooth outgoing Cauchy pairs in that norm suffices. Green representation gives
\(\sup_{|x|\ge 2L}\sqrt{|x|}\,|v(x)|\le C\|v\|\).
For disks and nearby central walls, \(S_D:X\to\) these Cauchy pairs is bounded, and converges in operator norm as the walls converge in \(C^2\). One justification is the exterior combined double and single layer with coupling \(-i\) on each central curve. Pulled back to a fixed parameter circle, its Dirichlet trace is half the identity plus compact integral terms. The double-layer kernel extends continuously across the diagonal, by the second-order graph expansion, and the single-layer singularity is a continuous factor times \(\log|2\sin((t-s)/2)|\). The corresponding operators on continuous functions vary in norm under \(C^2\) perturbations by these estimates. Uniqueness outside and the imaginary part of the interior impedance identity give injectivity, hence the bounded inverse persists by a Neumann series. The input traces vary in operator norm by interior derivative estimates for \(X\), and evaluation on the separated circle uses smooth kernels. This is the usual sound-soft combined field argument, e.g. Colton and Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*, 4th edition, [DOI](https://doi.org/10.1007/978-3-030-30351-8).

For an array \(A\) outside \(\overline B_{2L}\), put
\[
 V_d=P_d+S_A P_d,\quad P_d(x)=e^{ix\cdot d},\qquad
 T v=(S_A v)|_{\overline B_L}.
\]
We use \(V_d\) also for its restriction to this disk. If \(V_{d_1}\) is close to \(p^{(1)}\) and \(\|T\|\) is sufficiently small, solve
\[
                 p=V_{d_1}+T w(p).                                      \tag{2}
\]
On a small closed ball this is a contraction by the preceding estimates. Thus \(K=K(p),W=W(p)\) give exactly the same full pattern at \(d_1\): the field is \(V_{d_1}+w(p)+S_A w(p)\) in the common exterior, using the local continuation of \(w(p)\) down to \(K\) for the smaller obstacle. The solution depends continuously on the array parameters. As \(\|T\|+\|V_{d_1}-p^{(1)}\|\to0\), the two walls converge to the circles, uniformly for a uniform error bound.

For either central domain \(D=K,W\) and **every** incidence \(d\), the outgoing contribution from the center alone has exterior Cauchy data
\[
       v_{D,d}=(I-S_D T)^{-1} S_D V_d .                                  \tag{3}
\]
Indeed the incoming field at the center is \(V_d+T v_{D,d}\) and the field outside both the array and \(D\) is \(V_d+v_{D,d}+S_A v_{D,d}\). The inverse exists by a geometric series for small \(\|T\|\). Write
\[
 Q_A=(I-S_K T)^{-1}S_K-(I-S_W T)^{-1}S_W .
\]
Then \(Q_A\to\Delta\) in operator norm in the preceding limit. All operators on outgoing fields in these formulas factor through the Cauchy data, by exterior Green representation.

## 3. The observation equations

For a regular field \(f\) and an outgoing field \(v\) define the complex bilinear integral
\[
 [f,v]=\int_{\partial B_{r_0}} (f\,\partial_r v-v\,\partial_r f)\,ds .
\]
It is bounded in the norms just used. With \(\kappa=\sqrt{2/\pi}\,e^{-i\pi/4}\), one has
\[
 F(-e,d)=\frac{\kappa}{4i}[V_e,Q_A V_d],\qquad
 [\phi_n,\psi_l]=4i\,\mathbf 1_{n+l=0}.                                  \tag{4}
\]
For the first identity apply Green's formula between this circle and a large circle, excluding \(A\), to \(V_e\) and the difference of the two total fields at \(d\). Both \(V_e\) and the difference of the two total fields vanish on \(\partial A\). On the inner circle the difference is \(Q_A V_d+T Q_A V_d\), and two regular waves have zero bracket. On the outer circle the bracket of outgoing waves vanishes. The bracket with \(P_e\) is \(4i/\kappa\) times the far field at \(-e\), by the expansion of the plane wave and the Wronskian \(J_lH'_l-J'_lH_l=2i/(\pi r)\), which also gives the second identity. Equivalently use the outgoing representation on a fixed circle. For each obstacle the ordinary reciprocity identity gives \(F(-e,d)=F(-d,e)\).

## 4. Interpolating finitely many entries exactly

Collect the prescribed incidences and all negatives of the desired observation directions into a finite set of distinct directions \(d_1,\dots,d_s\). Keep the original \(d_1,d_2\) first. We will impose \(F(-d_i,d_j)=0\) for **every** pair from this set. The row and column involving \(d_1\) already vanish by (2) and reciprocity.

Choose distinct integers \(l_2,\ldots,l_s>b+20\). Use complex controls \(z_{ij}\) for \(2\le i\le j\le s\) in a closed Euclidean unit ball \(Z\). For \(0<\tau\le1\), prescribe the following regular targets:
\[
 f_1=p^{(1)},\qquad
 f_j=\mathbf 1_{j=2}p^{(20)}
       +\tau\left(\phi_{l_j}+\sum_{2\le i\le j}z_{ij}\phi_{-l_i}\right)
                 \quad(2\le j\le s).                                    \tag{5}
\]
At the circular reference, (4) and the diagonal scattering formula give
\[
 \frac{\kappa}{4i}[f_i,\Delta f_j]
       =\kappa\tau^2\delta_{l_i}(1+\mathbf 1_{i=j})z_{ij},
                   \qquad 2\le i\le j\le s.                              \tag{6}
\]
Only opposite angular orders pair, and their radial factors agree for both signs. The positive-positive and negative-negative terms therefore vanish. For \(i<j\), the term involving \(\phi_{-l_j}\) in \(f_i\) is absent by the triangular choice of controls. The special order 20 contributes zero. Formula (6) is an invertible diagonal linear map on these controls for each fixed \(\tau>0\).

Apply the [continuous disk array lemma](two-prescribed-array.md) with target disk \(B_L\) and these finitely many \(f_j\). Its hypotheses hold because the densities are finite trigonometric sums depending affinely on the controls, uniformly bounded for \(0<\tau\le1\). For any \(\eta>0\), it supplies a continuous family \(A(z)\) with
\[
 \sup_{j,z}\|V_{d_j}-f_j\|_X<\eta,\qquad
 \sup_z\|T\|\le C\eta,\qquad
 \sup_{z\in Z,\,e\in S^1}\|V_e\|_X\le C .                                      \tag{7}
\]
In the last supremum \(z\) ranges over the control ball and \(e\) over \(S^1\). Constants may depend on the finite set and \(L\) but are independent of \(\eta,\tau\). The operator bound on \(T\) uses the outgoing estimate in Section 2 for the circle of radius \(r_0\).

First fix \(\tau>0\). As \(\eta\to0\), the entries \(F(-d_i,d_j)\) for \(2\le i\le j\le s\) converge uniformly in the controls to (6), by (2)–(4) and (7). Divide each entry by its nonzero factor in (6). For sufficiently small \(\eta\) the resulting continuous vector is \(z+E_\eta(z)\) with \(\sup_z|E_\eta(z)|<1/2\). Brouwer's theorem on the real ball of twice the complex dimension gives a fixed point of \(z\mapsto-E_\eta(z)\). This proves exact equality at all the required entries, including arbitrary choices for which an incidence is the opposite of another. Only finitely many disks are needed for each choice of tolerance and finite set.

## 5. Size of the error elsewhere and what happens in the annulus

For each \(j\ge2\), \(\|\Delta f_j\|\le C'\tau\), uniformly on the ball. Equations (3) and (7) show that
\[
 \|Q_A V_{d_j}-\Delta f_j\|\to0\quad (\eta\to0)
\]
uniformly there for fixed \(\tau\). Choose \(\tau\) small first and then \(\eta\) sufficiently small. By (4) and the bound on **all** \(V_e\) in (7), \(\|F(\cdot,d_j)\|_\infty<\epsilon\) for every \(j\ge2\). These bounds apply to the fixed point just obtained.

Moreover, the angular coefficient of order \(+l_j\) of \(\Delta f_j\) on \(\partial B_{r_0}\) is \(\tau\delta_{l_j}H_{l_j}(r_0)\ne0\), independently of \(z\). Require also that the error in the preceding convergence be smaller than half the absolute value of each of these finitely many coefficients. Then \(Q_A V_{d_j}\ne0\). If the entire far field difference at \(d_j\) vanished, Rellich's lemma and connectedness would give
\[
                  Q_A V_{d_j}+T Q_A V_{d_j}=0
\]
on a collar of \(\partial B_{r_0}\). The outgoing first term would extend across the disk by the negative of the regular second term. An entire outgoing Helmholtz wave vanishes, contradicting \(Q_A V_{d_j}\ne0\). Thus the error for each added incidence is genuinely nonzero at some observation direction.

Finally let \(\tau\downarrow0\) and choose \(\eta\downarrow0\) as above. On any closed subannulus \(a<a'\le r\le b'<b\) of positive width, the two smaller-obstacle fields converge to \(Z_1(r)e^{i\theta}\) and \(Z_{20}(r)e^{20i\theta}\), respectively. Indeed the incident parts near the center are \(V_{d_j}+T v_{K,d_j}\), which converge in \(X\) to the corresponding reference inputs by (3), (5), (7). The same continuous-dependence argument as in Section 2 gives convergence of the central corrections on every such compact subannulus. Orthogonality of the four angular factors gives the asserted positive lower bound on the least Gram eigenvalue. The exteriors are connected because the finitely many convex components have disjoint closures. Rescaling by \(1/k\) multiplies the planar far-field coefficient by \(k^{-1/2}\), so choosing the tolerance accordingly proves (1) at any prescribed \(k\).

## What worked and what remains

The four-dimensional eigenspace is a genuine local two-field configuration. For the first physical wave the movable walls correct the small error from a finite array exactly. For a second physical wave the complex bilinear pairing allows an arbitrarily large finite set of further **exact** constraints. Using \(+l_j\) and \(-l_i\) separately makes the finite map invertible even when the observation direction is the negative of the incoming direction.

In this construction each added physical wave still has a deliberately nonzero positive outgoing angular coefficient. Fixing a dense sequence of receivers and taking a limit does not produce two identical full patterns for a single admissible pair. The arrays recede or change with the constraints. In the local limit the inputs are circular harmonics, not traveling plane waves at infinity. Even equality of the full second pattern to arbitrarily high accuracy does not remove this obstruction.
