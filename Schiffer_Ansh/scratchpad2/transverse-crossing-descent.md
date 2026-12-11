# Analyticity at an exposed transverse crossing of arbitrary planar soft walls

**Claim.** Let two one-sided \(C^2\) planar Dirichlet walls cross transversely at \(0\). Suppose on the union of their two local fluid sides there are two linearly independent real Helmholtz solutions of the same positive frequency, agreeing across the overlap, with zero traces on the four wall arms. Require each solution to be \(H^1\) on each fluid half-side in a neighborhood including the vertex. Both solutions extend real analytically to a full disk about \(0\). In particular both walls are real analytic at \(0\). No projective algebraicity, finite-sheet continuation or one-sided analyticity at the crossing is assumed.

For a physical pair at a point in the closure of the unbounded common exterior, the fluid overlap is a connected small wedge in a local crossing chart, so Rellich equality applies there. The two quadratures are independent on each open subset by the traveling plane at infinity. Thus a nonanalytic point of either wall on that exposed frontier forces agreement of the whole touching component. Indeed a free point would admit continuation from the other physical solution. Same-sided contact propagates along a component and opposite-sided contact is excluded by [the contact argument](../scratchpad/exposed-contact-and-rough-walls.md). A regular physical wall in a full analytic zero germ is analytic even at a singular zero by [the polar-coordinate argument](../scratchpad/nodal-marker-regularity.md).

There are two essential uses of the four arms. Each outside edge supplies one incident characteristic relation and sees a second one through an interior zero arc. The two edge constructions extend into the missing sector. A positive Volterra estimate forces them to agree there. The calculation uses \(k>0\) and distinct leading orders of two phases, the same obstructions that enter the [finite-sheet and asymptotic tests](../scratchpad/soft-planar-fractional-crossing.md).

## 1. Characteristic traces on the sector

Rotate and label so that the union of the two fluid sides has limiting angular interval \((0,\pi+\alpha)\), \(0<\alpha<\pi\). The four zero arcs have respective tangent directions \(0,\alpha,\pi,\pi+\alpha\). The two end directions are called edges. Work on a sufficiently small curvilinear sector \(S\) truncated at a circle. Its sections at small radii are single intervals with \(C^1\) endpoints as functions of radius.

We use the following error convention. On comparable radii \(r/2<|z|<2r\), the notation \(O_1(r^\lambda)\) bounds the function and its first derivatives in the rescaled variable \(z/r\), up to the edges. For \(O_{1,\beta}\) it also bounds their Hölder \(\beta\) seminorms on fixed-size rescaled coordinate patches. Take \(\beta=9/10\) and \(\tau=1/2\).

Every nonzero real phase has an integral leading order \(d\ge1\) and, after a real constant normalization and multiplication by \(2i\), expansion
\[
 u_d(z)=z^d-\bar z^d+O_{1,\beta}(r^{d+\tau}).
 \tag{1}
\]
Here \(z=x+iy\). First work separately on each of the individual physical half-sides, then compare on their open angular overlap. To justify the stated remainder, flatten the \(C^2\) edge by a conformal chart \(C^{1,\beta}\) up to it with nonzero derivative. One can use the harmonic conjugate pair of a positive harmonic function vanishing on the arc, using boundary regularity and the Hopf lemma. Odd reflection in the chart gives a bounded-potential equation \(\Delta h+Qh=0\) on a disk, with \(h\) real. Take a positive solution \(a\) there on a smaller disk by solving with boundary data one, using small-disk contraction for the Newton integral with Dirichlet kernel. Interior \(W^{2,p}\) bounds for bounded right sides give \(C^{1,\beta}\) regularity of both functions. For \(b=h/a\), one has \(\Delta b=-2\nabla\log a\cdot\nabla b\). Hence \(v=b_z\) satisfies \(\partial_{\bar z}v=c v\) with bounded \(c\), by division away from zeros and setting \(c=0\) there. Write \(v=e^B H\), where \(\partial_{\bar z}B=c\) is solved by the Cauchy integral and \(H\) is holomorphic by the product rule. Here \(B\) is \(C^\beta\) locally, by the \(O(h\log(1/h))\) modulus of the integral of bounded data on a disk, and belongs to \(W^{1,2}\) by the Fourier multiplier of modulus one for its other derivative. A finite order of \(H\) gives the leading harmonic polynomial of \(b\) by integrating the gradient. The scaled derivative error is \(O_{0,\beta}(r^\beta)\) relative to that order, since \(B(r\,\cdot)-B(0)\) has that norm. Multiplication by \(a\) and the chart change preserve the stated weaker bound. The leading harmonic must vanish on the tangent to each arm. See also the [one-sided expansion](../scratchpad/hard.md).

In particular \(e^{-2id\alpha}=1\). The leading space at a given order is one-dimensional, so by a real change of basis take two phases with orders \(m<\ell\). Put \(p=k^2/4\), and for any holomorphic function \(A\) write \(A^\#(w)=\overline{A(\bar w)}\). Let \(I A\) denote its primitive from zero in its sector, with limiting value zero. The functions in (1) admit independent characteristic continuations
\[
 U_d(z,w)=A_d(z)-A_d^\#(w)
  +\sum_{j\ge1}\frac{(-p)^j}{j!}
       \big[w^j I^j A_d(z)-z^j (I^j A_d)^\#(w)\big],
 \qquad z\in S,\quad w\in\bar S^{\,*}:=\{\bar z:z\in S\},
 \tag{2}
\]
with \(A_d(z)=z^d+O_{1,\beta}(r^{d+\tau})\). The physical slice is \(w=\bar z\).

Here are details ensuring that no continuation across an unknown edge entered (2). For fixed upper parameter \(z\) put
\[
 R(x,y)=\sum_{j\ge0}\frac{[-p(z-x)(-y)]^j}{(j!)^2}.
\]
With \(x\) a complex coordinate and \(y=\bar x\) on the physical integration path, set
\[
 A_d(z)=\int_0^{(z,\bar z)}
       \big[ R (u_d)_x\,dx + R_y u_d\,dy\big].
\]
The derivatives are characteristic (Wirtinger) derivatives. The form is closed since \(R_{xy}=-pR,\ (u_d)_{xy}=-pu_d\). The limit at the vertex is independent of the approach by (1), using paths of length \(O(r)\) in the truncated sector. Since \(R_y(z,\bar z)=0\), differentiation gives a holomorphic \(A_d\). Its derivative equals \((u_d)_z\) at the endpoint plus the integral with \(R\) replaced by its parameter derivative. The latter is \(O(r^{d+1})\), also in scaled \(C^\beta\) by varying the endpoint along short paths and differentiating the kernels. This gives the asserted bounds. Exchanging coordinates gives the other trace \(-A_d^\#\) by the imaginary normalization. Conversely (2) converges with derivatives on compact subproducts, satisfies \(U_{zw}=-pU\), and has these extracted traces. For the last assertion evaluate the same closed form in the product, first to \((z,0)\) along the limiting characteristic and then vertically at \(x=z\), where \(R_y=0\). Approximating the limiting path inside the product is valid by the bounds on the primitives. The difference from the physical \(u_d\) now has both extracted traces zero. The differentiated integral estimates on radius at most \(r\) bound the supremum of its gradient by \(C r^2\) times that same supremum, using the zero vertex value. Thus it vanishes for small \(r\).

## 2. A normalized first phase and two relations at either edge

Use the holomorphic coordinate \(t=A_m(z)^{1/m}\) tangent to the identity and its inverse \(z=F(t)\). It is univalent on a small truncated sector since the derivative differs from one by \(O(r^\tau)\) and pairs there can be joined by paths of length at most a fixed multiple of their distance. The latter follows by radially straightening the two boundary angles, a bi-Lipschitz change to a fixed sector of opening less than \(2\pi\). Similarly \(w=F^\#(v)\). Write \(D\) for the \(t\)-sector and \(D^*\) for its conjugate. Put
\[
 F(t)=t(1+f(t)),\qquad H_m(t)=A_m(F(t))=t^m,\qquad
 H_\ell(t)=A_\ell(F(t))=t^\ell(1+g(t)),
 \quad f,g=O_{1,\beta}(r^\tau).
\]
Put \(P_{d,0}=H_d,\ P_{d,j}=(I^j A_d)\circ F\), so \(P_{d,j}'=F' P_{d,j-1}\). In these coordinates (2) is
\[
 W_d(t,v)=H_d(t)-H_d^\#(v)+
 \sum_{j\ge1}\frac{(-p)^j}{j!}
 \big[(F^\#(v))^jP_{d,j}(t)-F(t)^j P_{d,j}^\#(v)\big].
 \tag{3}
\]
When both radii are comparable to \(r\), the sum is
\[
 -\frac{p}{d+1}tv(t^d-v^d)+O_1(r^{d+2+\tau}).
 \tag{4}
\]
All such estimates follow by integrating on length \(O(r)\) paths, since \(P_{d,1}=t^{d+1}/(d+1)+O_1(r^{d+1+\tau})\) and \(P_{d,j}=O((C r)^j r^d)\).

Let \(\rho_0=1,\ \rho_1=\rho=e^{-2i\alpha}\ne1\). On **each edge** there are two functions \(v_i\), one of them the physical \(\bar t\), satisfying
\[
 W_m(t,v_i)=W_\ell(t,v_i)=0,\qquad
 v_i=\rho_i t+O_1(r^{3+\tau}).
 \tag{5}
\]
Here on the edges the derivative estimate denotes the tangential derivative with \(t\) as parameter. Indeed (4) for \(m\) implies \(t^m-v^m=O_1(r^{m+2+\tau})\) on a physical zero by division by a factor near one. Thus each physical ray in the \(t\)-chart has angle differing from its tangent by \(O_1(r^{2+\tau})\). The lower edge at angle zero has \(v_0=\bar t\). To get \(v_1\), continue the near-\(\rho t\) simple root of \(W_m=0\) from the interior zero arc at angle \(\alpha\). From there down to the lower edge, the limiting angle of \(\rho t\) runs from \(-\alpha\) to \(-2\alpha\), strictly inside \(D^*\). After rescaling, (4) and the simple limiting root give a unique holomorphic branch in this region with the estimate (5), continuous with first derivatives to the edge. The second phase vanishes on that branch by analytic identity from the physical interior arc. At the top edge of angle \(\pi+\alpha\), use \(v_1=\bar t\) and continue \(v_0\) from the interior arc at \(\pi\). Its limiting angles in \(D^*\) run from \(-\pi\) to \(-\pi+\alpha\). This proves (5).

For later use consider the angular component \(Q\) of \(t\in D^*,\ \rho t\in D^*\) with limiting interval \((\alpha-\pi,0)\), the missing wedge. Write
\[
 B(v)=g^\#(v)+v(g^\#)'(v)/\ell,\qquad \delta=1/4 .
\]
We claim throughout \(Q\)
\[
 |B(t)-B(\rho t)|\le C |t|^{2+\delta}.
 \tag{6}
\]
To see this first use (5) in the \(\ell\) equation. Formula (4) gives \(g(t)-g^\#(v_i)=O_1(r^{2+\tau})\) along the corresponding edge. Thus \(B(v_0)-B(v_1)=O(r^{2+\tau})\) there, since \(t v_i'=v_i+O(r^{3+\tau})\). On the lower side of \(Q\) take the argument \(v_0=\bar t\) from the lower physical edge and replace \(v_1\) by \(\rho v_0\). On the upper physical edge take \(\rho^{-1}v_1\) for the argument on the other side of \(Q\) and replace \(v_0\) by that argument. The error in the replaced values of \(B\) is \(O(r^{\tau+\beta(2+\tau)})\), by the rescaled Hölder estimate, smaller than needed. These points cover both sides of \(Q\) near the vertex. The holomorphic difference divided by \(t^{2+\delta}\) on one branch has bounded boundary values and at most polynomial growth at zero. The maximum principle applies after multiplying by \(\exp(-\varepsilon e^{i\gamma}t^{-c})\) with small \(c>0\) and \(\gamma\) chosen for positive real part of \(e^{i\gamma}t^{-c}\) on the sector, then letting \(\varepsilon\downarrow0\). This proves (6).

## 3. Continuation from the edges by an ordinary differential equation

We extend \(F,H_\ell,P_{d,j},v_i\) holomorphically from each edge through a fixed fraction, say two thirds, of the missing opening. Superscript \(\#\) in this construction always evaluates the **original** known functions on \(D^*\). Only the unmarked functions are evolved. The following estimates both control the width of continuation and ensure that the original and new holomorphic pieces meet on the given physical edge.

Differentiate the four equations (5) in \(t\), using \(P'_{d,j}=F'P_{d,j-1}\). With \(Z=F(t),\ Y_i=F^\#(v_i)\), set
\[
 \begin{split}
 C_{di}&=\sum_{j\ge1}\frac{(-p)^j}{j!}
   [Y_i^j P_{d,j-1}-j Z^{j-1}P^\#_{d,j}(v_i)],\\
 D_{di}&=-(H_d^\#)'(v_i)+(F^\#)'(v_i)
 \sum_{j\ge1}\frac{(-p)^j}{j!}
   [jY_i^{j-1} P_{d,j}-Z^j P^\#_{d,j-1}(v_i)].
 \end{split}
\]
Solve the linear system
\[
 H'_d+C_{di}F'+D_{di}v_i'=0,\qquad d=m,\ell,\quad i=0,1
 \tag{7}
\]
for \(F', H'_\ell,v_0',v_1'\), with \(H'_m=m t^{m-1}\). Together with the primitive equations it is an analytic differential equation when both \(v_i\) are interior and the matrix is invertible. For example take the sequence of primitives in the Banach space of bounded sequences. The shift is bounded and the sums converge normally. The initial state on either edge obeys (7) tangentially.

Here are estimates on an arc \(|t|=r\) directed from one edge into the missing sector. Set
\[
 x=F',\quad y=H'_\ell/(\ell t^{\ell-1})-1,\quad z_i=v_i'/\rho_i,\quad
 h_i=(v_i/(\rho_i t)-1)/t^2 .
\]
Use as error size
\[
 E=r^\delta+|F/t-1|+|H_\ell/t^\ell-1|
   +\max_{d=m,\ell}|P_{d,1}/t^{d+1}-1/(d+1)|
   +|h_0|+|h_1|.
\]
Initially \(E=O(r^\delta)\). While \(E\) is sufficiently small, the higher histories obey \(|P_{d,j}|\le C(C_1 r)^j r^d\) for \(j\ge2\) as long as \(|F'|\le2\). Indeed their initial values have such bounds and successive integration along the arc uses total \(F\)-variation at most \(4\pi r\). We bootstrap both inequalities, improving them strictly below.

Write \(c_{di}=C_{di}/(d t^{d-1})\), \(a_{di}=\rho_i D_{di}/(d t^{d-1})\). Their first mixed terms give, uniformly,
\[
 c_{di}=-p\rho_i t^2/(d+1)+O(r^2 E),\qquad
 a_{di}=-1-\mathbf 1_{d=\ell}B(v_i)+p\rho_i t^2/(d+1)+O(r^2 E).
 \tag{8}
\]
Indeed the \(j=1\) terms use \(Y_i=\rho_i t(1+O(E))\), \(P_{d,1}\) as in \(E\), and the original-sector estimates for \((F^\#)'\) and \(P^\#\). The pure derivative contributes \(-(v_i/(\rho_i t))^{d-1}(1+\mathbf 1_{d=\ell}B(v_i))\). The terms \(j\ge2\) are \(O(r^4)\).

Moreover \(B(v_0)-B(v_1)=O(r^{2+\delta})\) on the arc while both coordinates stay in the known sector. From the lower edge, \(v_1\) stays at fixed angular clearance from the two sides of \(D^*\) up to two thirds of the missing opening. Apply (6) at \(v_0\), then use \(v_1-\rho v_0=O(r^3 E)\) and the scaled Hölder bound with \(\tau+2\beta>2+\delta\). From the upper edge apply (6) at \(\rho^{-1}v_1\) and use the angular clearance of \(v_0\).

The \(m\)-equation gives
\[
 z_i=1+\frac{p\rho_i t^2}{m+1}(1-x)+O(r^2 E(1+|x|)).
\]
Substitution in the \(\ell\)-equation gives
\[
 y=B(v_i)+p\rho_i t^2
       \left(\frac1{\ell+1}-\frac1{m+1}\right)(x-1)
       +O(r^2 E(1+|x|)).
\]
These are affine equations in \(x\), with the indicated errors bounding the constant and linear coefficients. Subtracting the latter two equations has a nonzero coefficient of \(x\) of magnitude at least \(c r^2\), since \(p\ne0,\ \rho\ne1,\ m\ne\ell\). Consequently the system is invertible and
\[
 |x-1|+|y|\le C E,\qquad |z_i-1|\le C r^2 E .
 \tag{9}
\]

For the arc parameter \(u\) measuring unsigned change in angle, the derivatives of the quantities inside the absolute values in \(E\) have magnitude at most \(C E\) by (9) and the primitive equations. Gronwall therefore gives \(E=O(r^\delta)\), and \(|x|<2\), throughout the stated travel for small \(r\). The coordinate starting on the boundary of \(D^*\) enters it transversely, since its angular speed differs from the signed unit speed by \(O(r^{2+\delta})\), its relative radial speed is \(O(r^{2+\delta})\), and the boundary angles have bounded logarithmic-radius derivatives. It remains inside to the stated endpoint. The other coordinate stays strictly inside with angular margin as above.

**Starting at a merely smooth edge.** For completeness fix a small positive starting radius \(r_0\), and vary the starting radius \(r\) in a small compact interval about it. Write \(t=t(r,u)=t_{\rm edge}(r)e^{\pm i u}\), with sign chosen inward to the missing region, and collect the unknowns into \(X\). The right side \(G(t,X)\) for \(dX/dt\) is continuous up to the starting state and holomorphic on the inside. Its only one-sided coefficient is evaluation of the known functions and first derivatives at the entering \(v_i\). The latter are \(C^\beta\) up to the edge. Hence on a small cone of state paths with initial point fixed and slope within a small fixed tolerance of the initial slope, the derivative of \(G\) in its arguments is bounded by \(C u^{\beta-1}\) for \(u>0\). Indeed the one entering coordinate has distance at least \(c u\) from the boundary by transversality, so a Cauchy estimate on a ball of radius proportional to \(u\) gives this bound even on the segment between any two states in the cone. All constants here may depend on \(r_0\). Integrating \(X_u=t_u G\) is a contraction for small times because \(u^{\beta-1}\) is integrable. The cone can be taken as the closed condition that the deviation from the initial affine path be at most a small constant times \(u\). Continuity makes it invariant.

The solution is \(C^1\) in the initial radius as well. For nearby radii the same integrable derivative bound holds along the segment of states in the following sense. In the entering coordinate connect their two starting points **along the \(C^1\) edge**, and interpolate their increments from these points linearly along that parameter. All interpolated increments lie in a common strictly inward cone for small time and a sufficiently small starting interval. Thus the connecting paths stay at distance at least \(c u\), with length bounded by a constant times the sum of the initial-radius difference and state difference. The remaining coordinates can be interpolated linearly. The integral equation and Gronwall yield local Lipschitz dependence. At each \(u>0\) the usual differential in the open domain applies. Dominated convergence with the integrable bound in the difference-quotient integral equation gives its variational equation and continuity of the derivative. Explicitly subtract the linear variational equation from the difference quotient, apply dominated convergence to the Taylor error at fixed \(u>0\) using the Lipschitz bound, then apply Gronwall to the difference.

Now \(X_r-t_rG\) has derivative in \(u\) equal to \(t_u G_X(X_r-t_rG)\). Its initial value is zero by the tangential equations, and the coefficient is integrable. Hence \(X_r=t_rG\) and \(X_u=t_uG\), proving holomorphy as a function of \(t\). Continuity and the original holomorphic functions glue across the edge for \(F,H_\ell,P_{d,j}\) by Morera's theorem. The argument continues ordinarily as soon as the two coordinates are interior. The a priori bounds preclude failure of the ordinary continuation at any positive intermediate time. The zero equations (5) hold on the extension by differentiation and their initial values.

Thus each edge construction gives the same estimates with \(\delta\) in place of \(\tau\) for \(f,g\) and their scaled first derivatives, and \(v_i=\rho_i t+O_1(r^{3+\delta})\). On any ray strictly inside the overlap of the two extensions the primitive histories of either extension can be integrated from zero **on that ray**. Indeed they satisfy the derivative equations there and tend to zero at the vertex.

## 4. No monodromy in the missing sector

Fix one ray strictly inside the overlap, and shorten it to \(0<|t|\le R\). For the two extensions denote differences by \(\Delta\), and use
\[
 \|a\|_\delta=\sup_{0<|t|\le R}|t|^{-\delta}|a(t)|,\qquad
 N=\|\Delta f\|_\delta+\|\Delta g\|_\delta+
        \|\Delta h_0\|_\delta+\|\Delta h_1\|_\delta .
\]
This is finite by Section 3. All known \(\#\) functions are the same for the two extensions. In particular both arguments in each comparison of their evaluations are a fixed angular distance from the boundary. Set
\[
 I_d b(t)=\int_0^1 s^d b(st)\,ds,\qquad M_d b=b/(d+1)-I_d b .
\]
Here \(I_d\) is a weighted radial average; \(I^j\) in (2) denoted iterated primitives.

We detail the difference estimates, since a uniqueness assertion for the initial-value problem away from zero alone would permit monodromy. A term written \(O_\delta(\epsilon N)\) has weighted norm at most \(C\epsilon N\), with \(\epsilon=R^\delta\). At \(v_i=\rho_i t(1+t^2 h_i)\), the difference of the pure \(m\) terms in (3), divided by \(m t^{m+2}\), is \(-\Delta h_i+O_\delta(\epsilon N)\). For \(\ell\) the corresponding expression is \(\Delta g/(\ell t^2)-\Delta h_i+O_\delta(\epsilon N)\). The variation of \(g^\#(v_i)\) after division by \(t^2\) costs only \(O_\delta(\epsilon N)\) by its derivative bound and \(|\Delta v_i|=|t|^3|\Delta h_i|\).

The first primitive has difference
\[
 \frac{\Delta P_{d,1}}{t^{d+1}}=
     \Delta f-d I_d\Delta f+
     \mathbf 1_{d=\ell}I_d\Delta g+O_\delta(\epsilon N).
\]
Indeed \(P_{d,1}=\int_0^t H_d\,dF\). In the linear variation of \(F\) integrate by parts to transfer its derivative to the leading monomial. In the products of small deviations transfer any differentiated difference to the other factor in the same way, using the first derivative estimates of Section 3. Thus no norm of a derivative of a difference is needed. The differences of all the higher primitives satisfy \(|\Delta P_{d,j}|\le C C_1^j |t|^{d+j+\delta} N\) by the same procedure applied to \(\int P_{d,j-1}dF\). The differences of the known primitives evaluated at \(v_i\) cost at most \(C C_1^j |t|^{d+j+2+\delta}N\), by their derivative bounds. Hence the \(j\ge2\) terms after division by \(d t^{d+2}\) all together contribute \(O_\delta(\epsilon N)\).

At \(j=1\), \(F^\#(v_i)=\rho_i t(1+O(r^\delta))\), \(P_{d,1}^\#(v_i)=\rho_i t^{d+1}(1/(d+1)+O(r^\delta))\). Consequently the normalized difference of the mixed term is
\[
 -p\rho_i\left(M_d\Delta f+
             \mathbf 1_{d=\ell}\ell^{-1}I_\ell\Delta g\right)
     +O_\delta(\epsilon N).
\]
Putting these estimates into (3) gives first
\[
 \Delta h_i=-p\rho_i M_m\Delta f+O_\delta(\epsilon N),\qquad
 \|\Delta g\|_\delta\le C R^2 N
\]
from the two equations. Using this last bound and subtracting the \(m\)-equation from the \(\ell\)-equation gives
\[
 \frac{\Delta g}{\ell t^2}
    =p\rho_i(M_\ell-M_m)\Delta f+O_\delta(\epsilon N).
\]
The left side is independent of \(i\). Thus
\[
 \|(M_\ell-M_m)\Delta f\|_\delta\le C\epsilon N .
\]
The operator \(M_\ell-M_m\) is a negative scalar multiple of the identity plus \(I_m-I_\ell\). The latter has operator norm at most
\[
 \int_0^1 (s^m-s^\ell)s^\delta\,ds
     < \frac1{m+1}-\frac1{\ell+1}.
\]
It follows that \(\|\Delta f\|_\delta\le C\epsilon N\), and the other estimates now give \(N\le C'\epsilon N\). Shrinking \(R\) proves equality on the ray. Holomorphic identity gives equality on the overlap.

We have a single holomorphic \(F,H_\ell\) on a punctured disk with \(F(t)=t+O(|t|^{1+\delta})\), \(H_\ell(t)=O(|t|^\ell)\). The singularities are removable, \(F'(0)=1\), and inversion recovers both \(A_d\) on a full disk. Formula (2) proves the claimed real-analytic descent.

## 5. Consequence and limit

For two matching physical obstacles \(D,K\), let \(G\) be their unbounded common exterior and \(J=\mathbb R^2\setminus G\) their filled union. Every nonanalytic point on an unshared component of either wall lies in the **interior** of \(J\). The nonanalytic locus on each such component is closed and hence has positive distance from \(\partial J\) whenever nonempty. In particular if \(p\) is such a point of \(\partial D\) with supporting normal \(n\) for \(D\) (so \(p\cdot n=h_D(n):=\max_{x\in D} x\cdot n\)), then
\[
                            h_K(n)> h_D(n).
\]
Indeed filling bounded pockets does not change any support maximum of the union, and an interior point cannot maximize a nonconstant linear functional. Thus a connected true obstacle with even one nonanalytic support point is identified against any rival obeying \(h_K(n)\le h_D(n)\) at that normal, once optional additional components are excluded. The marker by itself identifies the whole true component. For arbitrary rivals, the strict overshoot holds in a neighborhood of each such normal by continuity. Uniformly over all nonanalytic support markers of unshared components of a fixed matching pair, the overshoot is at least the distance of their nonanalytic loci from \(\partial J\). In particular the extreme support points of the two obstacles cannot both be nonanalytic in the same direction on unshared components.

In fact **every** continuous escape path from such a marker \(p\), lying in the open exterior of \(D\) after its starting point and reaching beyond both solids, must hit the interior of \(K\) at positive path parameter. Otherwise, on every compact path tail away from \(p\), a sufficiently small outward push in a tubular neighborhood of \(\partial K\) moves the tail into the open exterior of \(K\), preserving its positive clearance from \(D\) and fixing the far end. This gives points of \(G\) arbitrarily close to \(p\), a contradiction. In particular at a nonanalytic support marker every ray in the outward open half-plane must hit actual rival material. The same path test works at a concave marker with no supporting line.

If \(D,K\) have no shared component, their common field extends real analytically to an entire neighborhood of \(\partial J\). Each frontier point is either free for one solution or is an exposed transverse crossing. Tangencies are ruled out as above. The local extensions agree with the common field on a local connected exterior patch, by the smooth or transverse boundary geometry. Compactness gives a common small radius \(r>0\) such that every frontier point \(p\) has an extension on \(B(p,4r)\) agreeing with the common field on its exterior portion, by taking subballs of a finite chart cover. For any two overlapping \(r\)-balls the larger balls intersect in a connected set containing an exterior open patch near one center, so their extensions agree there. Restriction to the \(r\)-balls glues the extensions.

At an exposed nonanalytic marker there is now no transverse choice in the planar \(C^2\) class, even for an edge with no convergent series or with an arbitrarily flat nonanalytic remainder. An exposed transverse contact anywhere permits a single analytic field in a full neighborhood of that point. In particular this gives a continuation across both arms into the local solid overlap. It does not propagate Rellich equality into an arbitrary bounded component of common fluid. It also does not exclude a pair of analytic crossing walls. Even locally the two regular Bessel modes \(J_m(kr)\sin(m\theta)\) and \(J_{2m}(kr)\sin(2m\theta)\) have simultaneous transverse zero lines, and the argument permits them. A strictly nested pair has no contact to which the theorem applies. Thus the missing global step for the prescribed wave remains the exclusion of two distinct admissible candidates, including analytic pairs and separated walls.
