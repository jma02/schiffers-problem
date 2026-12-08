# Three finite shell contrasts can always give a strict one-plane test

Let $K\subsetneq H$ be compact regular closed sound-soft solids with connected exteriors in dimension $n\ge2$. Fix $k>0$ and the incident traveling plane, and choose any ball $B$ with $\overline B\subset H^\circ\setminus K$. In the exterior of $K$ use the fixed spatial profile

\[
  m_s=(1-s)1_{H\setminus K}+s1_B,\qquad 0\le s\le1.
\]

Write $p_t(s)$ for the outgoing column produced by the potential $t m_s$, in the free-identity scattering normalization. For every $\epsilon>0$ there are two rational strengths $0<t_1<t_2<\epsilon$ and two angular harmonic coefficients such that the projected differences $p_{t_i}(s)-p_0$ are complex-linearly independent for **all but finitely many $s\in[0,1]$**. In particular the independence holds for every sufficiently small positive $s$. The two strengths and coefficients may depend on $K,B,k,d,\epsilon$. The selection at $s=1$ uses only $K$ and the chosen ball, once the frequency and plane are fixed.

For Lipschitz $H$ every $s<1$ has hard endpoint $H$. At a fixed $s$ put $p=p_t(s)$ and use probability angular measure and inner product conjugate-linear in the first entry. The one-column quantities are $a(t)=-\Im(\dot p(d)+\langle p,\dot p\rangle)$, $A_s=\int_0^\infty a(t)\,dt$ and $E_s=\int_0^\infty\|\dot p\|_2^2/a(t)\,dt$. If $K,H$ match, they obey

\[
 A_s(E_s-2\pi)\ \ge\ \frac{\pi^2}{4}\,\lambda_{\min}(D_s^*D_s),       \tag{1}
\]

where the two columns of $D_s$ are the projected differences in the selected orthonormal angular coordinates. Thus matching requires a strict cost greater than $2\pi$ for every sufficiently small positive redistribution above. For arbitrary regular closed $H$, use smooth decreasing filled outer approximants $H_j$ and $m_{s,j}=(1-s)1_{H_j^\circ\setminus K}+s1_B$. The left side in (1) is then $\liminf_j A_{s,j}(E_{s,j}-2\pi)$, and the positive right side gives $\liminf_j E_{s,j}>2\pi$. This makes the three-contrast test available for every candidate pair by an arbitrarily small adjustment to its uniform shell profile. In the plane, a local boundary calculation also proves positive three-column width for the unchanged uniform shell at every matching pair. The corresponding all-dimensional conclusion remains open. [Uniform planar shell](329-uniform-planar.md) [Barrier area, cost and three-column inequality](327-nested-barrier.md#strict-one-column-test-from-three-finite-contrasts)

## A ball in any native exterior supplies two independent differences

Consider the profile $1_B$ alone. Write $a$ for the radius and use spherical harmonics about its center. At infinite strength the outgoing column tends to the hard column for $K\cup\overline B$. Indeed the truncated variational bound with penalty $t\|U_t\|_{L^2(B)}^2$ forces every bounded weak limit to vanish in $B$, hence to have zero trace on its smooth sphere. The native Dirichlet space is weakly closed and the ball has positive clearance from $K$, giving the Dirichlet space for the union by a partition of unity. The exterior stays connected since paths crossing the closed ball can be rerouted through its free annular collar. Outgoing uniqueness, compactness and the Gårding estimate give the uniform bound by normalization and identify the limit as in the volume-barrier proof. Denote its total field by $U_\infty$ and its outward radial derivative on the sphere by $q$. [Endpoint convergence](327-nested-barrier.md#the-fixed-volume-calculation)

Suppose all finite columns lie on one complex affine line. The hard column is on it by convergence. No $t>k^2$ has the hard column. Equality would make the exterior total agree with $U_\infty$ by Rellich and give zero boundary values for the positive interior operator $-\Delta+t-k^2$. The interior field would vanish. Continuity of field and radial derivative would then give zero Cauchy data outside the ball, contradicting the incident plane. Choose one such finite column. Rellich and continuation now give $U_t=U_\infty+c(t)W$ outside $K\cup\overline B$, with $W$ the outgoing difference selected using this column and $c(t)\ne0$ for $t>k^2$. Put $f=W|_{\partial B}$, $g=\partial_r W|_{\partial B}$. The same zero-trace argument shows $f\ne0$. The transmission conditions follow in trace duality from the weak equation with bounded potential.

For $\tau=\sqrt{t-k^2}>0$, let $D_\ell(\tau)$ be the interior Dirichlet-to-Neumann eigenvalue at degree $\ell$ for $-\Delta+\tau^2$. In every harmonic coordinate $i$ of degree $\ell$, the transmission condition reads

\[
   D_\ell(\tau) f_i=g_i+q_i/c(t).                                  \tag{2}
\]

With $\beta=(n-2)/2$, the regular radial solution is $r^{-\beta} I_{\ell+\beta}(\tau r)$. Its logarithmic derivative at $a$ gives, for each fixed degree,

\[
 D_\ell(\tau)=\tau-\frac{n-1}{2a}+O_\ell(\tau^{-1})
 \quad(\tau\to\infty),\qquad D_\ell(0)=\ell/a.
\]

The value at zero follows also from the harmonic extension $r^\ell$. [Modified Bessel large-argument expansions and their derivatives](https://dlmf.nist.gov/10.40.i)

Choose $i$ with $f_i\ne0$. Equation (2) implies $q_i\ne0$ and $1/(\tau c(t))\to f_i/q_i\ne0$. Dividing (2) in every coordinate by $\tau$ gives $f_j=(f_i/q_i)q_j$. For two nonzero coordinates of $f$ of degrees $\ell,m$, subtract (2) after dividing by the respective $f$ coefficients. The difference $D_\ell(\tau)-D_m(\tau)$ must be constant. Its large-$\tau$ limit is zero and its value at zero is $(\ell-m)/a$. Hence all of $q$ lies in one spherical harmonic degree.

On a free collar outside the sphere $U_\infty$ consequently equals the single-degree radial Helmholtz solution with zero value and derivative $q$ on the sphere, by uniqueness for the ordinary differential equation in each angular coordinate. This finite combination extends to the whole exterior of the ball and decays as $O(r^{-(n-1)/2})$ at infinity by the fixed-order Bessel asymptotics. Continuation identifies it with $U_\infty$ on the connected exterior of the union. The hard total is the unit-modulus traveling plane plus a decaying scattered field. This contradiction proves that the ball trajectory has complex affine dimension at least two. [Fixed-order Helmholtz radial asymptotics](https://dlmf.nist.gov/10.17.i)

## Transferring the ball calculation to a full shell

For a bounded real potential of these forms, each finite-strength column is real analytic in either parameter in a neighborhood of every real parameter under consideration. On a fixed volume window the outgoing resolvent identity gives inversion of $I+G M$, with $M$ multiplication by the potential. Compactness of $G$, outgoing uniqueness for the real potential and a local Neumann series give analytic dependence. In particular the ball differences $p_t(1)-p_0$ span at least two complex dimensions in every interval $0<t<\epsilon$. Otherwise projection onto the orthogonal complement of their span and the identity theorem would confine the whole trajectory to a line. By continuity the two strengths can be taken rational. Independence in the Hilbert space provides a nonzero two-by-two minor in an orthonormal angular harmonic basis. Hold those coordinates and strengths fixed. The determinant of the projected differences is real analytic in $s$ across the compact interval $[0,1]$ and nonzero at $s=1$, so its zero set there is finite.

For completeness, if all three columns are within distance $w$ of a complex affine line, after orthogonal projection their two differences are within $2w$ of a common linear space of dimension at most one. Thus $D_s$ is within $2\sqrt2 w$ in operator norm of a rank-at-most-one matrix, giving $w^2\ge\lambda_{\min}(D_s^*D_s)/8$. The three-column inequality $A(E-2\pi)\ge2\pi^2 w^2$ yields (1). [Fourier deficit of a closed column](327-nested-column.md#the-closed-column-and-the-equality-case)

For each fixed $s<1$, the weighted analogue of the barrier generator is $c_{n,k} F_t^*m_s F_t$ with $F_t$ the total-field map on the window. The trace-integral bounds and outer exhaustion in the barrier proof apply because $0\le m_{s,j}\le 1_{H_1^\circ\setminus K}$, $m_{s,j}\ge(1-s)1_{H_j^\circ\setminus K}$, and $m_{s,j}\to m_s$ strongly as multiplication operators. The upper comparison bounds the integrated generator trace. The positive lower multiple gives the same vanishing in the solid for unbounded strengths. At each finite strength the compact-window inverse converges, so the projected differences converge to $D_s$. The uniform bound on $A_{s,j}$ and the open-curve estimate give the claimed lower limits. All auxiliary measurements here are forward calculations for the proposed solids and the original plane. [Rough outer exhaustion and uniform bounds](327-nested-barrier.md#rough-outer-walls)

## One positive margin for all rivals containing a specified ball in a guard

Fix $K,B,k,d$ and a bounded guard containing $K\cup\overline B$ in its interior. Consider every rival $H$ inside the guard with $\overline B\subset H^\circ\setminus K$ and $K\subset H$. The same two strengths and angular coefficients chosen on the ball work simultaneously for this entire family whenever $s<1$ is sufficiently close to one. More precisely, put $\sigma=\sigma_{\min}(D_1)>0$ for the ball experiment. Then

\[
       A_s(E_s-2\pi)\ \ge\ \frac{\pi^2\sigma^2}{16}                 \tag{3}
\]

is necessary for every comparable matching rival in the guard. For a rough outer solid take the same lower limit as in (1). The choice of $s$ in this statement depends on the guard and the ball experiments, and is independent of the rival.

To see the uniformity, compress the native outgoing resolvent $G$ to one larger bounded window containing the guard and let $u$ be the native plane field on the window. At each of the two strengths $t_i$ start with the bounded inverse $R_i=(I+t_iG1_B)^{-1}$. The perturbation of the multiplication operator from $1_B$ to $m_s$ has norm at most $1-s$, for every allowed $H$. If $(1-s)t_i\|R_iG\|<1/2$, the Neumann series gives

\[
 \|(I+t_iGm_s)^{-1}u-R_i u\|
 \le 2(1-s)t_i\|R_iG\|\,\|R_i u\|.
\]

The source difference $t_i[m_s(I+t_iGm_s)^{-1}u-1_B R_i u]$ consequently has norm at most $C_i(1-s)$ with $C_i$ independent of $H$. The bounded outgoing source-to-far-field map bounds $\|D_s-D_1\|$ by $C(1-s)$. Choosing it below $\sigma/2$ gives (3). For a rough rival take its outer approximants within the larger window and apply the same estimate to each. This bound on the product uses a common open ball of added material. A uniform lower bound over all rivals without a specified common ball remains open.
