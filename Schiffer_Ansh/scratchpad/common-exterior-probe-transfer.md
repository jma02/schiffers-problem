# What a common exterior probe determines at one prescribed incidence

Fix \(n\ge2,\ k>0\) and one plane wave \(I_d=e^{ikd\cdot x}\). Let \(D_1,D_2\) be admissible bounded solids with connected exteriors and componentwise real Dirichlet or Neumann labels. Suppose their measured far-field columns agree. Write \(\Omega\) for the unbounded common exterior, \(U(x)=U_j(x,d)\) for the common total field there, and \(G_j(x,y)\) for the outgoing total Green function in background \(j\), normalized by \((-\Delta-k^2)G_j=\delta_y\). Let \(c_n\ne0\) be the outgoing far coefficient of the free fundamental solution with the plane phase stripped off. Reciprocity gives \(G_j^\infty(\theta,y)=c_n U_j(y,-\theta)\), including the direct source term. The difference \(H=G_1-G_2\) is symmetric and jointly real analytic on \(\Omega\times\Omega\), including its diagonal, since the identical free singularities cancel. [Potthast, mixed reciprocity and point sources, Theorems 2.1.4 and 2.1.15](https://webdoc.gwdg.de/ebook/e/2000/mathe-goe/habilita.pdf)

## 1. First variation and the backscatter identity

Add the same sound-soft ball \(P=B_\epsilon(z)\Subset\Omega\) to both backgrounds. Denote by \(S_j\) the boundary single-layer trace on \(\partial P\) with kernel \(G_j\), and let \(\sigma_j=S_j^{-1}U|_{\partial P}\). These inverses exist for small \(\epsilon\), as is also clear from the scaled equation below. The new exterior field is \(U_j-\int_{\partial P}G_j(\,\cdot\,,y)\sigma_j(y)\,ds_y\). In particular its far-field change is
\[
  F_{j,P}(\theta,d)-F_j(\theta,d)
     =-c_n\int_{\partial P} U_j(y,-\theta)\sigma_j(y)\,ds_y.
\]
Set \(t_\epsilon=(n-2)|S^{n-1}|\epsilon^{n-2}\) for \(n\ge3\), and \(t_\epsilon=2\pi/|\log\epsilon|\) for \(n=2\). After pulling its surface measure back to the unit sphere,
\[
 t_\epsilon^{-1}\sigma_j\,ds \longrightarrow
       U(z)\,dS/|S^{n-1}|\quad\text{in }H^{-1/2}(S^{n-1}).
\]
For \(n\ge3\), \(\epsilon^{n-2}G_j(z+\epsilon\xi,z+\epsilon\eta)\) converges as a single-layer map \(H^{-1/2}\to H^{1/2}\) to the invertible unit Newtonian sphere layer. Its constant equilibrium charge has total mass \((n-2)|S^{n-1}|\). The free Helmholtz layer at wavenumber \(k\epsilon\) tends to this layer in operator norm by the local fundamental solution expansion, whose correction has two additional orders of smoothing (with the logarithm in even dimensions), and the smooth scattered kernel tends to zero after scaling. In the plane the circular logarithmic layer is invertible on mean-zero densities and annihilates constants. The scaled operator has constant-charge block \(|\log\epsilon|/(2\pi)+O(1)\) when the charge variable is total mass. After removing the spatially constant part, the smooth background kernel differs from zero by \(O(\epsilon)\) in the indicated operator norm, and the free remainder is \(O(\epsilon^2(1+|\log\epsilon|))\). The right side is \(U(z)+O(\epsilon)\), hence the nonconstant density has norm \(O(\epsilon)\) and the displayed limit follows.

The first-variation difference divided by \(t_\epsilon\) is therefore
\[
    -c_n U(z)\,[U_1(z,-\theta)-U_2(z,-\theta)].
\]
At \(\theta=-d\) it vanishes for **every** common center, for **every** pair with the original column. The individual first-order backscatter response equals \(-c_nU(z)^2\), so this part is computable from the original exact data by Rellich continuation. The bilinear square is important.

At this same backscatter angle the second variation of the **difference** has an exact formula that avoids dimension-dependent self-interaction corrections. By the symmetry of the layers for the bilinear boundary pairing and the difference-of-inverses identity,
\[
 \boxed{\quad F_{1,P}(-d,d)-F_{2,P}(-d,d)
  = c_n\iint_{\partial P\times\partial P}
          \sigma_1(x)\,H(x,y)\,\sigma_2(y)\,ds_xds_y.\quad}
\]
Consequently
\[
 \lim_{\epsilon\downarrow0}
 \frac{F_{1,P}(-d,d)-F_{2,P}(-d,d)}{t_\epsilon^2}
       =c_n U(z)^2 H(z,z). \tag{1}
\]
Both formulas also hold for a union of separated soft probes with the corresponding block layer matrix. In (1) convergence of the charges in the indicated distribution norm suffices, since the scaled \(H\) tends to its central value in all smooth norms. No expansion of each individual backscatter through order \(t_\epsilon^2\) is required.

**Experiment outcome.** At generic angles a ball couples the fixed incident field to a different incident column. At the reciprocal backscatter angle the entire first-order response is already known. The first potential separation there is second order and measures the regular Green-function diagonal times the square of the original total field.

## 2. Distinct solids force a discrepancy of this diagonal

For any distinct obstacle geometries there is a smooth exposed boundary point \(p\) of one against an open free neighborhood of the other, with the appropriate side connected to \(\Omega\). One way to see this is to follow a path in the connected exterior of the second solid from infinity to the interior difference of the first. Its first wall contact stays a positive distance from the second solid; the local exterior half-ball is accessible. Interchange the two solids if necessary. If just the labels differ, the same geometric exterior is common and an entire smooth component has opposed conditions. For initially equal full columns the latter case alone also contradicts local Cauchy uniqueness directly.

Let \(\nu\) point to the fluid, \(z=p+\delta\nu\), and set \(M_\delta=\delta^{2-n}\) for \(n\ge3\), \(M_\delta=|\log\delta|\) for \(n=2\). At a boundary of one obstacle against free space the real part of its scattered self Green function has magnitude at least \(c M_\delta\) for small \(\delta\), with positive sign on a Neumann patch and negative sign on a Dirichlet patch. At a common patch with opposed labels these signed singularities add in the difference. Here is a variational proof for all the indicated dimensions and local labels.

Take a real nonnegative radial smooth unit-mass source \(f_\delta\) centered at \(z\) of radius \(\delta/4\), using the same fixed scaled profile. Its dual energy norm is \(O(\sqrt{M_\delta})\) in each fixed truncated exterior. Indeed an \(H^1\) extension to Euclidean space followed by the Fourier bound with weight \((1+|\xi|^2)^{-1}\) gives exactly this scale. After this normalization the sources converge weakly to zero in that dual: bounded smooth tests give convergence to zero, and they are dense in the primal energy space with the given separated homogeneous soft components. The same statement holds in free space.

For each fixed exterior truncate on one large sphere and use its exact outgoing Dirichlet-to-Neumann map. Replacing \(-\Delta-k^2\) by \(-\Delta+1\) changes this invertible truncated operator by a compact map from the energy space to its dual. The volume term is compact by Rellich, and on the fixed sphere the two Dirichlet-to-Neumann maps have the same principal symbol and difference of order minus one (equivalently use their spherical harmonic multipliers). Their inverse difference is compact by the resolvent identity. Thus the change of the scalar quadratic source response is \(o(M_\delta)\) for each geometry separately, even in dimensions where the individual unsmeared free resolvent difference is singular on its diagonal.

Write \(q_D=\langle f_\delta,R_{D,Y}f_\delta\rangle\) for the Yukawa response, \(w=R_{0,Y}f_\delta\) in free space and \(u=R_{D,Y}f_\delta\) in the tested exterior. Denote the full energy by \(E(v)=\int(|\nabla v|^2+|v|^2)\), taken on the appropriate domain. In either space the maximized functional \(2\langle f_\delta,v\rangle-E(v)\) has maximum \(q\), attained at the Yukawa solution, and the deficit from any trial is its squared energy distance from that solution. Locally \(u/\sqrt{M_\delta}\) is bounded in \(H^1\) and converges strongly to zero in \(L^2\), by the weak-source observation and compactness. Take a fixed cutoff \(0\le\chi\le1\), equal to one in a neighborhood of \(p\) and supported in its single wall chart, or in the free chart for the other obstacle. Cutting \(u\) gives \(E(\chi u)-E(u)\le o(M_\delta)\), since the only possible positive terms are bounded by \(C\int_{\operatorname{supp}\nabla\chi}(|u|^2+|u|\,|\nabla u|)\). For \(w\) the cutoff-gradient terms are \(O(1)\), by its explicit free kernel away from the moving source.

* At a hard patch, \(\chi w\) restricted to the exterior is allowed even in the presence of remote soft components. Its response gives \(q_D\ge q_0+\int_{D\cap B_\rho(p)}(|\nabla w|^2+|w|^2)-O(1)\).
* At a soft patch, \(\chi u\) extends by zero to a free-space energy trial. The free quadratic deficit is at least \(\int_{D\cap B_\rho(p)}(|\nabla w|^2+|w|^2)\), the error in replacing \(E(u)\) by \(E(\chi u)\) being at most \(o(M_\delta)\). This yields \(q_D\le q_0-\int_{D\cap B_\rho(p)}(|\nabla w|^2+|w|^2)+o(M_\delta)\).
* In a free chart both cutoff trials are allowed; they give \(q_D=q_0+o(M_\delta)\).

Here \(B_\rho(p)\) is a fixed smaller ball. Outside the source support \(w\) equals the positive free Yukawa kernel times a radial mean factor tending to one. In the solid's interior cone at \(p\) and on \(2\delta<|x-p|<\rho\), its gradient has magnitude at least \(c|x-p|^{1-n}\). Hence the energy integral over the cone is at least \(c M_\delta\) in every dimension \(n\ge2\).

Return to the real Helmholtz wavenumber by the compact comparison. In the difference of two backgrounds the kernel \(H\) solves the homogeneous Helmholtz equation separately and smoothly in both variables on the product of the source ball with itself. The spherical mean formula in each variable gives **exactly**
\[
    \langle f_\delta,(R_{1,k}-R_{2,k})f_\delta\rangle
                =m_\delta^2 H(z,z),\qquad m_\delta=1+O(\delta^2).
\]
The same argument with the free background gives the signed assertions. Thus for distinct obstacles \(z\mapsto H(z,z)\) cannot vanish identically on \(\Omega\). For \(n=2,3\) the classical diagonal growth estimates may also be used for exposed walls. [Potthast, Theorem 2.1.15](https://webdoc.gwdg.de/ebook/e/2000/mathe-goe/habilita.pdf)

**Experiment outcome.** Boundary geometry forces a nonzero diagonal response; unique continuation for an arbitrary analytic kernel from its diagonal would fail. Smearing the sources radially preserves the desired difference exactly and permits the coercive comparison in every dimension.

## 3. Deterministic separation with one extra scalar measurement

For each distinct equal-column pair the function \(U(z)^2H(z,z)\) is nontrivial real analytic on the connected common exterior. Therefore in **every** common exterior open ball there is an open dense set of centers such that every sufficiently small common soft ball separates the pair at the *single fixed output direction* \(-d\). This conclusion holds at every prescribed \(d,k\).

For a finite candidate catalog take a common center in the finite intersection of these open dense sets, then one radius below the minimum of the finitely many thresholds. A countable catalog also admits one center and one radius. Use the Baire theorem in an exterior ball beyond the common enclosing ball of all candidates, leaving a positive uniform range of safe radii. At a center in the countable intersection every pair has a nonzero small-radius coefficient (1). The difference of its two backscatters is real analytic in the positive radius within the safe range: scale the layer to the unit sphere for radii below the first ball interior Dirichlet resonance, and use analytic inversion. Each pair excludes only a discrete set of radii, so a radius outside their countable union exists in every subinterval of the safe range. The construction refers to actual altered configurations. It supplies no such extra backscatter measurement for an unaltered obstacle. [Common one-column enclosure](reciprocity-and-confinement.md)

For comparison, with two separated points \(x,y\) the iterated, mixed first-order insertion coefficient of the backscatter after the two single-ball responses have been subtracted equals \(2c_n U(x)U(y)G_j(x,y)\), in each background. First take the derivative at \(x\) in the presence of the ball at \(y\), obtaining \(-c_nU_{j,P_y}(x,d)^2\). Its first variation as the \(y\)-ball shrinks is the stated expression by the first-order point-source field change in §1. The two-point coefficient recovers the full symmetric Green kernel on an open probe region wherever \(U\ne0\). The single-ball second-order difference in (1) already separates the obstacle class.

**Experiment outcome.** Even one backscatter receiver can distinguish every member of a given finite or countable list from every other member through one extra probe configuration. This is a deterministic existence statement about altered data. It leaves the original one-wave comparison unchanged.

## 4. Exact lossless control preserving a nonzero original obstacle column

In three dimensions take any nonempty physical soft or hard obstacle with nonzero scattering at the prescribed \(k,d\), for example a sphere. In a small exterior chart write \(Z=\nabla\Re U\times\nabla\Im U\). There are points with \(Z\ne0\) and \(U\ne0\). Indeed along a far ray with \(\omega\ne\pm d,\ F(\omega,d)\ne0\), the leading cross product is a nonzero constant times \(r^{-1}\Im(e^{ik(r-d\cdot x)}F(\omega,d))\,d\times\omega\) along a sequence of phases. [Far-gradient expansion](hard-lie.md)

Choose such an \(x_0\). Compare the original obstacle in the homogeneous medium with the **same** obstacle in the smooth real symmetric acoustic tensor
\[
       A_\tau=I+\tau a\,Z\otimes Z,\qquad \tau>0,\quad
       a\ge0,\quad a\in C^\infty_c(B_\rho(x_0)).
\]
The density term in \(\nabla\cdot(A_\tau\nabla U)+k^2 U=0\) is unchanged. Since \(Z\cdot\nabla U=0\), this added medium preserves the complete physical total field of the original incidence at every point, and its nonzero far column. It is uniformly positive, compactly supported as a perturbation, passive and reciprocal. It also preserves the two real quadratures pointwise.

Choose \(z\) close to \(x_0\), displaced in the direction of \(Z(x_0)\), with \(U(z)\ne0\). For a sufficiently small such displacement \(Z(x_0)\cdot\nabla_yG_0(x_0,z)\ne0\), because the free point singularity dominates the bounded obstacle correction. Then choose \(\rho<|z-x_0|/2\) and \(a\ge0\) supported sufficiently close to \(x_0\) with positive integral. The standard variational resolvent identity, differentiating the fixed bounded inverse on a truncated exterior, gives
\[
 \left.\partial_\tau G_\tau(z,z)\right|_{\tau=0}
       =-\int a(y)\,[Z(y)\cdot\nabla_y G_0(y,z)]^2\,dy\ne0
\]
for the derivative of the regular part. The square is complex bilinear; shrinking the support makes the nonzero integrand lie in a common open complex half-plane. The free singularity is unchanged near \(z\), so no differentiating at a singularity is involved. Formula (1) now separates the two physical backgrounds at one small soft probe, although their original nonzero plane column and entire original total field coincide identically. The distinction here is a medium coefficient, outside the problem's homogeneous impenetrable-obstacle class. This controls exactly which deductions do and do not follow from local field equality, passivity, reciprocity and radiation alone.

**Experiment outcome.** The nonzero measured column can survive an exact physical perturbation while the probed backscatter changes. This construction uses an anisotropic coefficient and leaves the obstacle itself fixed. The scalar version below tests that additional restriction separately.

## 5. An isotropic real control at every prescribed frequency and dimension

An explicit smooth scalar refractive index can instead preserve the free plane-wave column exactly. Let \(H=H(r)\) be a real smooth radial compactly supported function, positive near zero, and set \(g(r)=r+\epsilon H'(r)\), so \(g'>0\) for sufficiently small real \(\epsilon\). Take \(H\) constant near \(0\), and choose the positive radial scalar \(\sigma\), equal to one for large radius, by integrating
\[
        (\log\sigma)'=
    \frac{(n-1)g/r^2-g''-(n-1)g'/r}{g'}.
\]
It is smooth, constant near zero, and positive. The phase \(\phi=(d\cdot x)g(r)/r\) satisfies \(\nabla\cdot(\sigma\nabla\phi)=0\) by the separated radial ODE for the angular degree-one harmonic. With \(A=\sqrt{\sigma}\), the total solution
\[
            U_\epsilon=Ae^{ik\phi},\qquad
            N_\epsilon=|\nabla\phi|^2-\frac{\Delta A}{k^2 A}
\]
satisfies \(\Delta U_\epsilon+k^2N_\epsilon U_\epsilon=0\). Here \(N_\epsilon\) is smooth real, equals one outside a compact set, and is positive for sufficiently small \(|\epsilon|\). The total solution equals the original plane wave exactly outside that set. This construction uses a spatially scalar local coefficient, and works at each chosen \(k,d\).

To verify that other illuminations distinguish it, differentiate at zero. The formula for \(\sigma\) gives \(\partial_\epsilon A|_0=-\tfrac12\Delta H\). Also \(\partial_\epsilon\phi|_0=\partial_dH\). Hence
\[
   \partial_\epsilon N_\epsilon|_0
           =2\partial_d^2 H+\frac{\Delta^2 H}{2k^2}.
\]
In the Born derivative for incidence \(e\) and observation \(\omega\), at \(\xi=k(\omega-e)\) the Fourier factor is
\[
   \left[-2(d\cdot\xi)^2+\frac{|\xi|^4}{2k^2}\right]\widehat H(\xi).
\]
It vanishes throughout the original on-shell column \(e=d\), in agreement with exact invisibility there. For \(e\perp d,\ \omega=-e\) it equals \(8k^2\widehat H(2ke)\), which is positive if \(H\) is nonnegative, nonzero and supported sufficiently close to the origin. The Lippmann–Schwinger inversion at small coefficient norm makes that changed far coefficient nonzero for all small nonzero \(\epsilon\). There must also be an exterior center where the two backgrounds' probe first variations differ: their \(e\)-incident total fields differ in the common free exterior, and the original \(d\)-wave is everywhere nonzero there. Section 1 then applies using output \(\theta=-e\).

**Experiment outcome.** The first control preserves a genuine nonzero obstacle column and even the two underlying real solutions everywhere. The second keeps the material scalar and the illumination arbitrary. Both exactly rule out promoting separation after a probe insertion to a contradiction for the unmodified configurations by reciprocity and conservation alone. Neither constructs two distinct homogeneous impenetrable obstacles with the same original column. Such a promotion would have to use an additional feature of their boundary conditions or topology.

## 6. Complementary control entirely within the homogeneous obstacle class

In three dimensions illuminate concentric sound-soft balls with the regular monopole \(j_0(k|x|)\), the uniform spherical Herglotz superposition of plane waves. At a ball of radius \(a\) the scattered field is \(-j_0(ka)h_0^{(1)}(k|x|)/h_0^{(1)}(ka)\). Using \(j_0(s)=\sin(s)/s\) and \(h_0^{(1)}(s)=-i e^{is}/s\), their ratio is \((1-e^{-2is})/2\), periodic in \(s\) with period \(\pi\). The two radii \(a=\pi/(4k)\) and \(b=5\pi/(4k)\) consequently have the same **nonzero** scattered field throughout their common exterior. These are actual connected homogeneous impenetrable obstacles at the given positive \(k\).

Reciprocity for this incident field pairs it with spherical averaging over the observation directions. Replacing backscatter by that one averaged receiver, the layer identities of §1 hold with the common total monopole in both factors. The diagonal discrepancy in §2 diverges at the exposed larger sphere, so the effect of one sufficiently small exterior probe distinguishes the two balls at second order for an open dense set of centers. No lack of smoothness, connectedness, or material homogeneity accounts for this exact counterexample; here the changed assumption is the incoming Herglotz wave. This complements §4, which keeps the actual traveling plane wave and uses a variable acoustic tensor.

**Experiment outcome.** Propagation of probe separation back to a common unprobed field already fails for genuine smooth homogeneous soft obstacles under a single regular incoming mode with nonzero scattering. The two controls isolate the roles of an individual traveling wave and a homogeneous exterior in the original question.

## 7. Two measurable coefficients of the unmodified self Green function

Put \(m=(n-1)/2\) and \(L=(\Delta_{S^{n-1}}+m(1-m))/(2ik)\). The first two coefficients of the regular self Green function on the long ray opposite the incidence are determined by the original one-wave column:
\[
 G_D^s(-Rd,-Rd)
   =c_ne^{2ikR}R^{1-n}\left[
      F(-d,d)+\frac{2}{R}(L_\theta F)(-d,d)+O(R^{-2})\right].\tag{2}
\]
Here \(G_D^s=G_D-\Phi_k\) is smooth at the diagonal. To verify (2), the normalized outgoing solution \(e^{ikr}r^{-m}a(r,\theta)\) solves
\[
       a_{rr}+2ik a_r+r^{-2}(\Delta_S+m(1-m))a=0.
\]
For leading coefficient \(b(\theta)\), the next one is \(Lb/r\). For the two-variable jointly outgoing scattered point kernel, apply this expansion in each argument on an enclosing sphere. Its leading joint far coefficient at \((r\alpha,s\beta)\) is \(c_nF(\alpha,-\beta)\), by mixed reciprocity and the outgoing expansion. Green's representation on a sphere twice gives joint expansions, uniform with angular derivatives and for any finite number of radial asymptotic orders. The resulting coefficients at \(1/r\) and \(1/s\) apply \(L\) in the respective variable. At \(\alpha=\beta=-d\) these are equal because \(F(\alpha,-\beta)=F(\beta,-\alpha)\). This proves (2) at every prescribed incidence, without adding a probe.

In particular for any hypothetical equal-column pair, its regular kernel difference \(H\) satisfies on two backward cones
\[
 |H(r\alpha,s\beta)|\le C(rs)^{-m}
       (|\alpha+d|+r^{-1})(|\beta+d|+s^{-1}). \tag{3}
\]
To see the product, take the factored joint kernel in the independent variables \(r^{-1},s^{-1}\) and the two angular charts. It extends with bounded first derivatives in each group and bounded mixed derivatives to both zero faces by the joint sphere representation and differentiated outgoing kernel asymptotics. With \(r^{-1}=0,\alpha=-d\) it is identically zero for every point of the second group: its outgoing coefficient is proportional to \(U_1(s\beta,d)-U_2(s\beta,d)=0\). The second face vanishes identically for the same reason. Applying the fundamental theorem of calculus successively in the two groups gives (3). In particular \(H(-Rd+p,-Rd+q)=O(R^{-n-1})\) for any bounded offsets \(p,q\), gaining two powers over the unrestricted outgoing product.

The missing order in (2) includes \(L_\alpha L_\beta F(\alpha,-\beta)\), whose angular arguments both vary. There is an exact lossless control showing the two-power bound in (3) cannot be improved by reciprocity and the fixed plane-wave condition alone. In a homogeneous background take the tensor \(I+\tau a\,e\otimes e\) with \(e\perp d\), \(a\ge0\) smooth and compactly supported. The original incident plane wave remains the exact total field. At a remote point \(x=-Rd\) the regular diagonal derivative in \(\tau\) is \(-\int a(y)(\partial_e\Phi_k(y+Rd))^2\,dy\); uniformly on the support,
\[
 \partial_e\Phi_k(y+Rd)
     =c_n ik(e\cdot y)e^{ikd\cdot y}e^{ikR}R^{-m-1}
                  +O(R^{-m-2}).
\]
Taking \(a\) in a small ball about a point with \(e\cdot y\ne0\) gives a nonzero coefficient of \(e^{2ikR}R^{-n-1}\) in the derivative. On a fixed enclosing sphere the resolvent and all the indicated asymptotic coefficients are analytic in \(\tau\) near zero; the coefficient is therefore nonzero for all sufficiently small positive \(\tau\). This example again has a compact medium contrast, not two different impenetrable boundaries.

**Experiment outcome.** The original prescribed column fixes the first two amplitudes of an otherwise unmeasured self Green function, as well as a two-variable decay estimate for any collision. The singular diagonal still distinguishes different obstacles near an exposed wall. Enhanced decay at infinity is consistent with a nonzero diagonal between the two regions, as the lossless control shows.
