# Which parts of a measured column can persist near a list threshold?

Use the filled union \(P\), reference enclosure \(W\), measured discrepancy \(f=F-F_W\), work \(Z\), and reporting ball \(B\) from the [signed enclosure test](109-signed-enclosure.md). Suppose more than \(2^{s-1}\) candidates in \(\bar W\) have the measured column. Set
\[
 \mu=\lambda_{3s}^D(W),\quad \Delta=k^2-\mu,\quad
 E=\ker(-\Delta_W^D-\mu),\qquad r=3s-N_W^{<}(\mu).
\]
The conclusions below apply for \(0\le\Delta\le\epsilon(W,s)\). The candidate shapes and the strength of the incident-plane scattering are unrestricted. Assume \(W\) smooth in this note. A prescribed enclosure gives bounds for its sublist; an independently certified enclosure of the whole fiber gives bounds for the full list.

## A trace estimate from the modes carried by one candidate

There is an orthonormal \(r\)-frame \(\phi_i\in E\) such that the boundary loads \(p_i=\partial_{\nu_W}\phi_i\) satisfy
\[
 \left|\int_{\partial W}p_i\bar z\,dS\right|
                   \le C_W\sqrt\Delta\,\|z\|_{H^1(B)}
       \quad\text{for every }z\in V_P .                                \tag{1}
\]
To see this, take the \(3s\)-dimensional trial space of the tree chambers, each chamber inside \(P\), and remove all components in the lower enclosure modes by imposing orthogonality. At least \(r\) dimensions remain. Orthogonal projection onto \(E\) is injective there for \(k^2<\mu_+\), the next distinct level. Take an orthonormal frame in its image and write the preimages as \(v_i=\phi_i+h_i\), with \(h_i\) in the upper spectral space. Expanding the Rayleigh bound gives \(\|h_i\|_{H^1_0(W)}\le C_W\sqrt\Delta\) (using the gradient norm and Poincaré). Extend by zero. For \(z\in V_P\), both \(z\) and its gradient vanish almost everywhere on \(P\), while the chamber trial and its gradient vanish almost everywhere off \(P\). Thus \(Q_\mu(v_i,z)=0\) for the volume form on \(B\). Integrating \(Q_\mu(\phi_i^0,z)\) over \(W\) gives precisely the boundary integral in (1). Subtraction proves the estimate even when the chamber and the enclosure touch.

If a test load on the wall is \(p=\sum_i b_i p_i\) with smooth multipliers extending to \(B\), (1) bounds its dual norm on \(V_P\) by \(C_W\sqrt\Delta\sum_i\|b_i\|_{W^{1,\infty}(B)}\). Multiplication preserves the zero condition on \(P\). In particular if each possible orthonormal frame has no common zero of its conormals on the wall, the sum of their squares has a uniform positive lower bound, by compactness of the frames and wall. For every reciprocal plane conormal \(q_{-\omega}=\partial_\nu U_W(\cdot,-\omega)\), take \(b_i=q_{-\omega}p_i/\sum p_j^2\) on the wall and extend by a fixed collar cutoff. The multiplier bounds are uniform. Since
\[
  f(\omega)=\gamma_{n,k}\int_{\partial W}q_{-\omega}\,v\,dS,\qquad
               v=U_P-U_W^0,\qquad \|v\|_{H^1(B)}^2\le C\Re Z ,
\]
we obtain \(\|f\|_\infty\le C\sqrt{\Delta\Re Z}\). Formula (1) of the signed test also gives \(|Z|\le C\|f\|_\infty\). It follows that
\[
                         \|F-F_W\|_\infty\le C\Delta .                 \tag{2}
\]
The linear bound applies to the measured plane only. Other input directions on the native candidates need not agree. For the planar unit disk at \(s=1\), \(\mu=j_{1,1}^2\), \(r=2\), and the two conormals are proportional to the cosine and sine on the wall. Their squared sum is a positive constant, so (2) applies.

## In three dimensions the missing angular data have two possible sources on the sphere

Take \(W\) to be the unit ball in three dimensions and \(s=1\). The first excited eigenvalue \(\mu=j_{3/2,1}^2\) has multiplicity three; two modes are forced by (1). Their wall conormals are constant multiples of \(e_1\cdot x,e_2\cdot x\) for orthonormal real vectors. They vanish together at the antipodes \(a,-a\), \(a=e_1\times e_2\). There are two complex numbers \(c_+,c_-\), independent of the receiver, such that
\[
 \left\|f(\omega)-c_+ q_{-\omega}(a)-c_- q_{-\omega}(-a)\right\|_{C^0_\omega}
                    \le C\sqrt{\Delta\Re Z}.                          \tag{3}
\]
This places an upper bound on the part of the measured difference that cannot be fitted by two antipodal reference responses. The axis and the two coefficients may be fitted using the observed column; they are shared by every observation angle.

For the proof, put \(b_\pm(x)=(1\pm a\cdot x)/2\). Subtract \(b_+(x)q_{-\omega}(a)+b_-(x)q_{-\omega}(-a)\) from \(q_{-\omega}(x)\). The result vanishes at both poles. On each polar chart use \(e_1\cdot x,e_2\cdot x\) as coordinates. Integrating the derivatives of the remainder along coordinate rays expresses it as those coordinates times smooth coefficients. Away from both poles divide by \((e_1\cdot x)^2+(e_2\cdot x)^2\) as above. A fixed rotated partition of unity gives uniform multiplier bounds, since the reference conormals are smooth in both the point and the receiver. Apply (1) to this remainder and the physical difference \(v\). The remaining coefficients are \(c_\pm=\gamma_{3,k}\int b_\pm v\,dS\), yielding (3).

For a test using just the first angular moment, define
\[
    M=\int_{S^2}\omega f(\omega)\,d\omega\in\mathbb C^3 .
\]
Each template in (3) is rotationally symmetric about \(a\). Its first moment is a complex multiple of that real axis. Consequently the smaller singular value of the real \(3\)-by-\(2\) matrix with columns \(\Re M,\Im M\) must satisfy
\[
                \sigma_2([\Re M,\Im M])^2\le C\Delta\Re Z .           \tag{4}
\]
This follows by approximating the matrix by the rank-one template moment. If the measured real and imaginary dipoles point too far in different directions, no second candidate fits in the ball. Formulas (3) and (4) allow the measured discrepancy to be arbitrarily small; they involve its angular content and work as well as its size. Constants are uniform in direction and near the indicated threshold; their optimal numerical values are undetermined. [Earlier three-dimensional estimate from dipole concentration](../../Schiffer_Ansh/scratchpad/soft-ball-threshold-explicit.md)

## A positive boundary measure for general smooth enclosures

There is a corresponding restriction for every nearly filled \(P\subset\bar W\) without a wall-conormal hypothesis. Define \(w_P\in V_P\) by
\[
 (w_P,z)_{H^1(B)}=\int_{\partial W}\bar z\,dS,\qquad
 \tau_P=\|w_P\|_{H^1(B)}^2.
\]
Use the ordinary inner product with no trace condition on the reporting sphere. Testing with the negative part shows \(w_P\ge0\); \(\tau_P=\int_{\partial W}w_P\le C|W\setminus P|\) by the trace inequality. When \(P\ne\bar W\) is a filled union, connectedness of its exterior gives an open wall patch outside \(P\), so \(\tau_P>0\). Define the probability measure \(d\rho_P=w_P\,dS/\tau_P\) there, on the whole reference wall. For any sequence \(m=|W\setminus P|\to0\) and compact positive frequency band,
\[
 f(\omega)=\gamma_{n,k}\tau_P\!
       \int_{\partial W} q_{-\omega}(x)q_d(x)\,d\rho_P(x)+o(\tau_P), \tag{5}
\]
uniformly in both angles. The arbitrarily rough inner material can affect the leading pattern through a positive measure. The same measure applies to every output of the comparison with this one filled union.

For detail, the normalized static solutions \(w_P/\sqrt{\tau_P}\) converge to zero in \(L^2(B)\). Every weak limit vanishes in \(W\) by the missing-volume argument, and solves the homogeneous coercive equation outside \(\bar W\) with zero inner trace and natural zero Neumann data on \(\partial B\), by testing in \(V_{\bar W}\). For a smooth wall load \(q\), extend it smoothly with compact support in \(B\). Let \(v_q\) solve \(a_k(v_q,z)=\int_\Gamma q\bar z\). Then
\[
                  \|v_q-qw_P\|_{H^1(B)}=o(\sqrt{\tau_P}).
\]
Indeed, compare \(a_k(qw_P,z)\) with the defining static form tested against \(\bar qz\). Integrate the term \(\bar z\nabla q\cdot\nabla w_P\) by parts on the whole ball. All resulting errors are bounded by \(C_q\|w_P\|_{L^2}\|z\|_{H^1}\); there is no wall term for the products of globally defined Sobolev functions. The uniform inverse for \(a_k\) gives the claim. For each bounded reciprocal load \(p\),
\[
 \left|\int_\Gamma p z\,dS\right|
 \le \|p\|_\infty\int_\Gamma |z|\,dS
 \le \|p\|_\infty\sqrt{\tau_P}\|z\|_{H^1(B)}
\]
by testing the static form with \(|z|\). Thus the error in the observable pairing is \(o(\tau_P)\), proving (5) for the physical smooth loads, whose extensions have uniform derivative bounds on a fixed collar. With the coercive form in both slots the same argument gives \(\|z\mapsto\int_\Gamma q\bar z\|_{V_P'}^2=\tau_P\int |q|^2d\rho_P+o(\tau_P)\) for those loads.

In particular, along a long-list sequence with \(\Delta=o(\tau_P)\), extract a limiting frame in (1) and a weak limit of the probabilities. The static formula and (1) imply that the limit measure is supported on the simultaneous conormal zeros of that frame. This explains the antipodal sites in the three-dimensional example. If \(q_d\) is bounded away from zero, (2) in note 109 and (5), or the same wall-pairing proof with \(p=\overline q_d\), show \(\Re Z/\tau_P=\int |q_d|^2d\rho_P+o(1)\). In that case the observable normalized column \(f/(\gamma_{n,k}\Re Z)\) approaches the closed convex hull of the known angular functions \(q_{-\cdot}(x)/\overline{q_d(x)}\) on the wall. This last normalization can degenerate at a zero of the incident conormal.

There is a local work test even when the incident conormal has zeros. On any nearly filled sequence with \(f\ne0\), define for smooth real \(b\) on \(\partial W\)
\[
    J_P(b)=\frac{\int_{\partial W} b\,\overline{q_d}\,
                           \operatorname{Tr}U_P\,dS}{\Re Z}.
\]
The single column determines the exterior trace and hence this quantity. Along a subsequence these functionals converge on every smooth \(b\) to integration against a positive probability measure on the wall, regardless of the size of \(\Re Z/\tau_P\). To prove this normalize \(v\) by \((\Re Z)^{1/2}\). The normalized fields \(y\) are bounded by note 109, tend to zero strongly in \(L^2(B)\), and carry asymptotically unit gradient energy. Indeed (2) of that note gives \(\Re a_k(y,y)=1\). On a free annulus through the reporting sphere, the outgoing continuation and interior estimates give smooth convergence to zero, so its boundary form tends to zero. Inside \(W\), on compact sets disjoint from the wall, the test \(\chi^2 y\) is admissible with zero load. Caccioppoli and the vanishing \(L^2\) norm there make its local gradient energy tend to zero. The same local bound holds on compact exterior sets. Thus subsequential limits of \(|\nabla y|^2dx\) are probability measures supported on \(\partial W\). Extend \(b\) smoothly with compact support in \(B\) and test the equation against \(by\). Its mass and mixed gradient terms vanish by strong \(L^2\) convergence, giving \(J_P(b)=\int_B b|\nabla y|^2+o(1)\). In particular for each fixed strictly positive weight \(b\), the measured real local work must be positive throughout a sufficiently narrow list-threshold band for \(f\ne0\), since \(\min_{\partial W}b>0\). Different weights can be tested using the same column. Formula (1) of note 109 avoids the inward continuation needed for a general weight.

The bounds price a full angular discrepancy away from the reference. If the enclosing shape itself gives the measured pattern, every discrepancy in these formulas is zero. Excluding a second filling with that same pattern is still necessary for the unconditional result.
