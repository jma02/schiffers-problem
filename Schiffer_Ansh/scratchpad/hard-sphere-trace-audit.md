# Independent audit of the all-frequency hard-sphere trace proof in three dimensions

The candidate argument uses the phase difference \(\zeta=s-r=(b-1)/t\), where \(r=1/t>0,\ s=x\cdot d,\ b=s/r\) on the real meridian, with \(k=1\). I verified the two compactifications, the differential-equation signs, the continuation of its integral curve, and the polynomial trace step below. Together with the [sphere-to-meridian reduction](zonal-data.md) and the separated two-radius energy identity, they identify a true hard sphere from one prescribed complex far field at any \(ka>0\), against all admissible \(C^2\) rivals.

## Experiment 1. Track one physical component through the two coordinate systems

Write \(W=e^{ir}t A(t,b)\), \(F(b)=A(0,b)\), \(c=(i-t)A-t^2A_t-btA_b,\ d=A_b,\ E=e^{i\zeta},\ B=iE+t^2d\). Then \(U_r=e^{ir}tc,\ U_s=e^{ir}B\) for the independent coordinates \(r,s\). A superscript \(\#\) reflects an entire function's two complex arguments and conjugates its value. Both the meridional gradients of \(U\) and \(U^\#\) are tangent to a physical hard wall. Their determinant gives the polynomial relation on that wall
\[
 P(t,b,E)=-ic-ic^\# E^2+t^2(cd^\#-dc^\#)E=0 .
\]
The [hard resultant derivation](ball-meridian-audit.md) takes the derivative of this evaluated scalar along \(\nabla U\), producing a polynomial \(Q\) in the formal indeterminate \(E\). At \(t=0\),
\[
 P=F-F^\# E^2,\qquad Q=(b-1)E^2P_E.
\]
At generic \(b\ne1\) these have degrees two and three and nonzero resultant, since \(F,F^\#\) are not identically zero. Their entire resultant thus contains the real arc in a complex curve. Choose an irreducible component \(C\) through a regular subarc. On its normalization for \(t\ne0\), the equations with the *actual* exponential hold everywhere by the identity theorem, as do the two tangency identities. One explicit tangency identity is
\[
 (U_r+bU_s)\,ds-(bU_r+U_s)\,dr=0,
\]
and likewise for \(U^\#\). Its pullback is a holomorphic differential, so its continuation requires no globally defined graph.

If \(c=0\) identically on the physical arc, the gradient is parallel to \(d\) wherever \(U_s\ne0\), making a straight axis-parallel meridian and hence a cylindrical patch. This is excluded by the [algebraic-patch theorem](hard-sphere-algebraic.md). If \(U_s=0\) identically as well, \(U\) has a constant trace and zero gradient there; choose a nontrivial real phase that annihilates the constant. Its zero Cauchy data imply it vanishes everywhere by unique continuation, contrary to the incident wave. Thus \(c\) and \(c^\#\) are each nonzero as functions on \(C\), by their values on the real arc. Constant-\(r\) components already give concentric spherical patches. Consider the nonconstant-\(r\) case henceforth.

No point \((0,b_0)\) with \(b_0\) finite belongs to \(C\). Indeed suppose a local normalized parameter at such a point is \(\tau\). The degree-two equation \(P(t,b,e^{i\zeta})=0\) with non-identically-zero leading coefficient bounds \(|e^{i\zeta}|\) by a fixed power of \(1/|\tau|\) near zero. The function \(\zeta=(b-1)/t\) is meromorphic in \(\tau\), and its exponential could not satisfy this upper bound if \(\zeta\) had a pole. Therefore \(b\to1,\ \zeta\to L\in\mathbb C\). On this Puiseux place write \(s=r+L+o(1),\ ds/dr=1+o(1/r)\), using convergent local series. The physical and reflected normal equations continue from the real arc. As in the [grazing-branch calculation](hard-sphere-algebraic.md), along a lift with real positive \(r\to\infty\) their unstarred equation gives \(L=0\), and then their pair gives \(F(1)=\overline{F(1)}\). The forward optical theorem says \(\Im F(1)>0\). This excludes the finite-\(b\) contact with \(t=0\). Since \(C\) is closed analytic, it follows that on its points with \(|b|\le M\) the value \(|r|\) is uniformly bounded for each fixed \(M\).

For the \(\zeta\)-compactification set \(\widetilde P(t,\zeta)=P(t,1+t\zeta,e^{i\zeta})\) and evaluate \(b=1+t\zeta\) in all coefficient functions. Its derivative along the tangent gradient, after division by \(t e^{ir}\), is
\[
 D=-t(tc+b B)\widetilde P_t+\zeta(tc-B)\widetilde P_\zeta .
\]
This is entire and vanishes on the arc. At \(t=0\) put \(P_0=F(1)-\overline{F(1)}e^{2i\zeta}\); then \(D_0=-i\zeta e^{i\zeta}P_0'\). The nonzero forward imaginary part makes \(P_0(0)\ne0\); the derivative \(P_0'\) never vanishes. Thus \(\alpha=1/P_0(0)\), \(\beta=(1-\alpha P_0)/D_0\) are entire in \(\zeta\) (the only potential singularity is removable at zero), and \(\log^+|\beta|\le C(1+|\zeta|)\) directly from its exponential formula. Hence
\[
 H=\alpha\widetilde P+\beta D,\quad
 H(0,\zeta)=1,\quad
 \log^+|H(t,\zeta)|\le C(1+|t|)^2(1+|\zeta|).
\]
The growth follows from \(\log^+(|A|+|c|+|d|)\le C(1+|t|)(1+|b|)\), also for fixed derivatives, and \(b=1+t\zeta\).

Choose an irreducible component \(Z\) of \(\{H=0\}\) through the same regular physical subarc. It never meets \(t=0\), since \(H(0,\zeta)=1\). Its image under \((t,\zeta)\mapsto(t,1+t\zeta)\) lies in the old \(C\) by analytic continuation of the local curve inclusion: the inverse image of the closed analytic set \(C\) is an analytic subset of \(Z\) containing the subarc. Thus the previously established finite-\(b\) bound does apply on the new curve. In particular
\[
 \sup_{Z,\ |\zeta|\ge Y}\frac{|r|}{|\zeta|}\longrightarrow0\qquad(Y\to\infty).
\]
Failure would produce \(r_n\to\infty\) with \(b_n=1+\zeta_n/r_n\) bounded. Also \(r\) is bounded over bounded \(\zeta\) because \(H(0,\zeta)=1\).

**What worked.** Two different entire equations play distinct roles. The old resultant excludes large radius at bounded angle by a local Puiseux argument. The new normalized equation permits uniform counting in the phase-difference coordinate.

**Where a shortcut fails.** Upper bounds on the coefficients of \(P\) do not give an upper bound on \(|\log|E||\) by a quadratic root estimate when an extreme coefficient is small. The local finite-order argument is valid at a *finite analytic point*, where an actual Puiseux parameter controls such smallness. It is not a pointwise estimate at infinity.

## Experiment 2. Check the elementary escape estimate on one complex ray

Let \(\eta=r\zeta+\zeta^2/2=(s^2-r^2)/2\). With \(\nabla U=e^{ir}(tc\nabla r+B d)\), \(\nabla s=d,\ \nabla r\cdot d=b\), direct computation gives
\[
 e^{-ir}\nabla\eta\cdot\nabla U=c(b^2-1),\qquad
 e^{-ir}\nabla\zeta\cdot\nabla U=(b-1)(tc-B).
\]
Their quotient holds along the complexified tangent curve, by continuations of the differential in Experiment 1. It gives
\[
 \frac{dr}{d\zeta}=-1-\frac r\zeta+
     \frac{(1+b)c}{\zeta(tc-B)} .
\]
The reflected field gives the same formula with \(c,d\) replaced by \(c^\#,d^\#\), and \(B\) by \(B_-=-i e^{-i\zeta}+t^2d^\#\).

On the disk \(|\zeta-iY|\le Y/4,\ Y>0\), the reflected incident factor has modulus \(e^{\Im\zeta}\ge e^{3Y/4}\). For \(|r|\ge R\ge2\), the entire growth bounds give \(|c^\#|+|d^\#|\le \exp(C'(1+Y/R))\). Fix \(R\) large enough that \(C'/R<1/4\). For all sufficiently large \(Y\), \(|tc^\#-B_-|\ge e^{3Y/4}/2\), uniformly throughout this regime. Since \(|\zeta|\ge3Y/4\) and \(|b|\le1+5Y/(4R)\), the last term of the reflected ODE is uniformly exponentially small. The middle term \(r/\zeta\) tends to zero uniformly on \(Z\), by Experiment 1. Thus \( |dr/d\zeta+1|<1/2\).

If \(Z\) had a point \((r_0,iY)\) with \(|r_0|\ge2R\), put \(v=r_0/|r_0|\) and follow \(\zeta=iY-u v,\ 0\le u\le Y/4\). On this lift
\[
 \frac{d}{du}\Re(r\bar v)=-\Re(dr/d\zeta)>1/2 .
\]
In particular it cannot hit \(|r|<R\). To justify continuation, the conormal relation near any possible limiting point of this path has nonvanishing \(\zeta\)-component, since \(b-1=t\zeta\ne0\) and \(tc^\#-B_-\ne0\). The right-hand side is holomorphic in \((r,\zeta)\) there. Each local normalized branch of \(Z\) satisfying \(dr/d\tau=G(r,\zeta)d\zeta/d\tau\) lies on the unique analytic ODE graph through that point: compare with its analytic initial-value solution or straighten \(\partial_\zeta+G\partial_r\) analytically. Thus the projection is locally a graph even at an apparent branch crossing. At any finite endpoint the derivative bound makes \(r\) Cauchy with finite limit, and \(|r|\ge R\) keeps \(t\) finite and nonzero. Closedness of \(Z\) retains this limiting point on \(Z\); the local graph extends farther. Hence the full segment lifts. At its endpoint \(|r|\ge Y/8\) while \(|\zeta|\le5Y/4\), contradicting the uniform \(r=o(|\zeta|)\) if such points existed for arbitrarily large \(Y\).

**What worked.** The sign of the escape direction increases the projection of \(r\) on its *initial* radial unit vector, even when \(r_0\) is not real. Only an \(O(Y)\) segment is required, and the entire segment stays in the upper exponential cone.

**Where a shortcut fails.** The derivative is not close to \(-1\) in every direction of the \(\zeta\)-plane. The result needed below is the boundedness of *all* roots on just the one ray \(\zeta=iY\), for large real \(Y>0\).

## Experiment 3. Check the degrees, the summability threshold, and the poles

Jensen on the \(t\)-slices of \(H\) yields \(N_Z(T,\zeta)\le C(1+T)^2(1+|\zeta|)\) since \(H(0,\zeta)=1\). For every integer \(p\ge3\), \(S_p(\zeta)=\sum_{Z_\zeta}r^p\) is entire with intersection multiplicities. The [soft trace argument](sphere-complex-trace.md) applies with the area of the curve in a rescaled \(t/T\) bidisk \(O(T^2)\), from the normalized \(H\) and Poincaré–Lelong. The smooth-cutoff error and dyadic fiber tail are now \(O(T^{2-p})\), which is why \(p=2\) is not used. For \(|t|<1\) the root count is \(O(1+|\zeta|)\), and globally \(|r|=O(1+|\zeta|)\) by Experiment 1; the tail \(|t|\ge1\) has \(\sum|r|^p=O_p(1+|\zeta|)\). Cauchy's estimates give \(\deg S_p\le p+1\). By Experiment 2, on \(\zeta=iY\) even the \(|t|<1\) roots have bounded \(|r|\), giving \(|S_p(iY)|=O_p(1+Y)\). A polynomial with this bound on one ray is affine.

For a fixed fiber use \(L_\zeta(w)=\sum r^3/(1-wr)\). This is meromorphic in \(w\), with normal convergence away from the discrete poles by \(\sum |r|^3<\infty\). Each pole \(w=t\) has residue \(-r^2\) times its positive multiplicity. Coincident poles mean identical \(r\)'s, so their residues cannot cancel. The Taylor coefficients \(S_{j+3}\) are affine in \(\zeta\), whence
\[
 L_\zeta=(1-\zeta)L_0+\zeta L_1 .
\]
All \(t\)-values on \(Z\) now lie in the countable union of the pole sets of the two fixed fibers. Connectedness of \(Z\) forces \(t\) to be constant. Applied to each off-axis wall patch, separated spherical modes exclude every constant radius except the true one. Density off axis and compactness of each smooth connected component finish the physical result.

**What worked.** Polynomial growth in all directions and linear growth on a single ray suffice. The high-power generating function avoids a divergent second trace.

**Where it stops.** This audit uses the stated phase normalization, a strictly positive forward optical imaginary part in dimension three, and the integer-power outgoing sphere expansion. It does not extend these components to other dimensions or to general true obstacles.
