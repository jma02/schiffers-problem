# What one receiver column gives by reciprocity and rigid motion

Fix a positive \(k\) and a traveling incidence \(d\in S^{n-1}\). The sound-soft obstacles are bounded \(C^2\) solids with connected exterior. The measured data are the complex far field for this incidence at every receiver. The finite-list theorem permits a second incidence chosen from the first datum. To dispense with that measurement one would need to distinguish the members using their **common** first column. The reciprocal incidence row and a second receiver functional are exactly calculable, but take identical values for all members. There is a separate use of these identities: a proposed congruence between two members predicts a whole extra column for one of them. Its compatibility with the first column gives an exclusion test, without making a second measurement. [Finite-list theorem](../Schiffer_Ansh/two_wave.tex)

## Angular derivatives of the actual fixed obstacle

Use \(a_D(\omega,e)\) for the far kernel in the scattering normalization \(S_D=I+A_D\), where \(A_D\) has kernel \(a_D\) relative to area measure on the sphere. This differs from the usual outgoing far field by a known, nonzero complex factor depending only on \(n,k\). Write \(f(\omega)=a_D(\omega,d)\). Reciprocity and losslessness give
\[
 a_D(\omega,e)=a_D(-e,-\omega),\qquad S_D^*S_D=S_DS_D^*=I.
\]
The normalization is important in identities adding a point value to an integral of products. [Colton, Coyle and Monk, §4](https://www.math.ucdavis.edu/~saito/data/scattering/colton-coyle-monk-inv-acoust-scat.pdf)

* **Receiver derivatives.** Every tangential derivative of \(f(\omega)\), of every order, is known. Rellich and the exterior outgoing expansion also determine every spatial derivative of the physical field in the far exterior and along its common analytic continuation.
* **A full incident row.** At the one receiver \(-d\), \(a_D(-d,e)=f(-e)\) for **every** incidence \(e\). All tangential incident derivatives of this row are therefore known, at every \(e\). For a difference of candidates the whole row is zero. This is one scalar of each new column.
* **A second, weighted receiver reading.** The \((d,e)\) kernel identity for \(A_D+A_D^*+A_D^*A_D=0\) gives
  \[
  a_D(d,e)+\int_{S^{n-1}}\overline{f(\omega)}\,a_D(\omega,e)\,d\sigma(\omega)
       =-\overline{f(e)}. \tag{1}
  \]
  Thus the fixed functional on the left of (1) and all its incident derivatives are known. For two members of the list, each incident-column difference and each of its derivatives is annihilated by evaluation at \(-d\) and by the functional on the left. There is no reason for either separate summand of (1) to be known at a new incidence.
* **Moving backscatter.** In one local chart \(e(s)\) through \(d\), write \(K(s,t)=a_D(-e(s),e(t))\). Then \(K(s,t)=K(t,s)\) and \(K(s,0)=f(-e(s))\). Along any curve, the first derivative of \(K(t,t)\) at zero is twice the derivative of \(f(-e(t))\). Its second derivative also contains \(2\partial_1\partial_2 K(0,0)\). Reciprocity symmetrizes the mixed jet and does not give its value. The same issue occurs in higher mixed derivatives.

The extra incident combination supplied by time reversal can also be identified exactly. For \(C h(\omega)=\overline{h(-\omega)}\), reciprocity and unitarity imply \(S_D C S_D=C\). Applying this to the point incidence gives \(S_D C(\delta_d+f)=\delta_{-d}\). Delta inputs here are evaluated through the smooth kernels, or by taking smooth approximate identities in the kernel equations. This experiment includes the known smooth input \(Cf\) together with \(\delta_{-d}\); its field is the conjugate of the original total. It propagates both real phases of that total to a discrepancy wall. It does not provide the response to \(\delta_{-d}\) alone. [Physical time-reversal argument](../Schiffer_Ansh/scratchpad/time-reversal.md)

There is one real frequency constraint worth retaining. In the same \(k\)-dependent scattering normalization the optical identity reads \(2\Re a_D(d,d)+\|f\|_2^2=0\) at every \(k\). Therefore
\[
 \Re\left[\partial_k a_D(d,d)+
        \int\overline{f(\omega)}\,\partial_k a_D(\omega,d)\,d\sigma(\omega)\right]=0 .
\]
The coefficients of this functional are measured and its value is zero for every candidate. Its imaginary part and the frequency derivative as a function of receiver are not recovered by this operation. When working with the ordinary far field, the derivative of the known normalization factor must also be included.

## What propagates to a discrepancy wall

Let \(D_1,D_2\) agree on \(f\) and let \(G\) be the unbounded common exterior. The total fields agree in \(G\), as do all their Cartesian derivatives there. At a smooth portion of an exposed Dirichlet wall the common trace of \(U\) is zero. For \(X(x)=Bx+b\), \(B^\mathsf T=-B\), the trace of the differentiated field is
\[
       X\cdot\nabla U=(X\cdot\nu)\,\partial_\nu U .
\]
The trace vanishes under tangential motion. For a general rigid generator it is inhomogeneous. Nor does a single zero far-field reading of an incident derivative imply equality of its fields in \(G\); Rellich requires the whole far pattern. This prevents extending the two scalar identities above as independent zero-Dirichlet eigenfunctions on a bounded discrepancy.

Rigid-motion covariance, for \(g x=Qx+b\), is
\[
 a_{gD}(\omega,e)=e^{ik(e-\omega)\cdot b}\,a_D(Q^\mathsf T\omega,Q^\mathsf Te).
 \tag{2}
\]
Translations of the obstacle are fully predictable from \(f\) for the same incidence by the phase multiplier. The derivative along a common rotation of obstacle, receiver and incidence follows (2). Infinitesimally, the derivative for rotating the **obstacle** at fixed directions includes \(-D_\omega a[B\omega]-D_e a[Be]\). The receiver term is known; the obstacle derivative is an extra unknown. If a rigid motion is known to preserve the particular obstacle, (2) really does give the other incident column on that orbit. To infer an equality of columns of two obstacles this way, both must admit the suitable symmetry, or their relative motion must autonomously supply the column as below. [Rigid covariance for axisymmetric obstacles](https://arxiv.org/abs/2005.01541)

There is a distinct obstruction for the frequency derivative. With \(L=-\Delta-k^2\), both \(k\partial_kU\) and \(x\cdot\nabla U\) solve \(LV=2k^2U\). The first vanishes on the fixed wall; the second has trace \((x\cdot\nu)\partial_\nu U\). Their difference is the outgoing shape derivative for dilating the obstacle, obtained by differentiating \(U_{tD}(x;k,d)=U_D(x/t;tk,d)\). In the **ordinary** outgoing normalization it has far field \(\frac{n-1}{2}F+k\partial_kF\). Its trace is \(-(x\cdot\nu)\partial_\nu U\). Even for a smooth bounded discrepancy chamber with a Dirichlet mode \(U\), putting \(x\cdot\nabla U\) into Green's identity recovers the nonzero Rellich boundary integral
\[
  \int_{\partial\Omega}(x\cdot\nu)|\partial_\nu U|^2\,dS
          =2k^2\int_\Omega |U|^2\,dx .
\]
Discarding that boundary integral produces a false contradiction. Equality of the full frequency derivatives, if separately measured, would put a genuine zero-trace solution of the forced equation on the discrepancy and yield a contradiction. Fixed-frequency incident angular derivatives solve homogeneous Helmholtz and supply no such volume source. [Frequency-crossing proof](frequency-crossing.md)

For a direct check on the logical implication, take orthogonal unit functions \(u\) constant and \(v(\omega)\) proportional to \(t\cdot\omega\) with \(t\perp d\). With \(P\) the respective orthogonal projections, set
\[
 S_1=I+(e^{i\alpha}-1)P_u,\qquad
 S_2(k)=I+(e^{i(\alpha+\gamma(k-k_0))}-1)P_u+(e^{i\beta}-1)P_v
\]
with nontrivial phases and \(\gamma\ne0\). Both operators are exactly unitary, reciprocal, and have analytic kernels for their smooth parts. At \(k_0\) their columns at \(d\) agree and are nonzero. Their full incidence derivatives in direction \(t\) differ in the \(v\) channel, and their frequency derivatives differ in the constant channel. The mixed jet of moving backscatter can differ as well. This refutes a deduction using the operator identities alone. These operators are not asserted to arise from obstacles. [Related operator test with arbitrarily high angular contact](../Schiffer_Ansh/scratchpad/soft-angular-slopes-reciprocity.md)

## The complementary frequency quadrature measures stored energy

There is a physical interpretation of the imaginary part missing from the differentiated optical identity. Use ordinary sphere area and \(C_k=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}\), so the ordinary outgoing far coefficient is \(C_k a_D\). At a common first column let \(h=\partial_k(a_{D_1}-a_{D_2})(\cdot,d)\) and write \(\ell_f(h)=h(d)+\int\overline f h\,d\sigma\). For any ball \(B_R\) containing both obstacles one has
\[
 |C_k|^2\,\Im\ell_f(h)
 = \int_{B_R\setminus D_1}|U_1|^2\,dx
       -\int_{B_R\setminus D_2}|U_2|^2\,dx . \tag{5}
\]
Indeed, Green's second identity on each truncated fluid gives
\(\int_{\partial B_R}(\bar U_j\partial_r\partial_kU_j-\partial_kU_j\partial_r\bar U_j)
=-2k\int_{B_R\setminus D_j}|U_j|^2\).
The physical wall contributes zero because \(U_j=\partial_kU_j=0\) there. On the reporting sphere \(U_1=U_2=U\) with equal normal derivatives, so subtraction leaves the flux of \(\bar U\) with \(V=\partial_k(U_1-U_2)\). Outside the sphere \(V\) is homogeneous and outgoing with ordinary far coefficient \(C_kh\): all derivatives of the common incident wave and of the radial outgoing factor multiplying the zero scattered difference cancel. Its flux with the conjugate scattered part is \(2ik|C_k|^2\int\bar f h\). Its flux with the conjugate incident plane is \(2ik|C_k|^2h(d)\), by stationary phase on the large sphere. For that last calculation the factor \(ik(1+\omega\cdot d)\) selects the stationary point \(d\); the other stationary point has zero leading coefficient. Thus \(\ell_f(h)\) is purely imaginary with (5). The integrals' difference is independent of \(R\) because both totals agree outside.

For \(D_1\Subset D_2\) the right side is \(\int_{D_2\setminus D_1}|U_1|^2>0\), by unique continuation. Thus one **specified real frequency functional**, using the measured \(f\) as weight, strictly orders every nested chain in a candidate list: \(\Im\ell_f(\partial_k a_D(\cdot,d))\) is larger for the smaller solid. Only its complementary real part follows from the first column. For nonnested rivals (5) is a signed difference, so this particular functional has no general strict-sign conclusion.

An exact normalization check uses a radial illumination only for verification. In three dimensions take incident \(j_0(kr)\) with density \(1/(4\pi)\) and concentric balls of radii \(r_1<r_2=r_1+\pi/k\). Their monopole scattering eigenvalues \(e^{-2ikr_j}\) coincide. The flux expression for this input gives \((2\pi/k)^2\,2(r_2-r_1)/(4\pi)=2\pi(r_2-r_1)/k^2\). Integrating the squared modulus of the smaller ball's total \(e^{-ikr_1}\sin(k(r-r_1))/(kr)\) over the shell gives exactly that mass.

## A one-column exclusion for congruent candidates

Suppose \(D\) and \(QD+b\) both produce \(f\). This hypothesis makes no symmetry assumption on \(D\). Put \(e=Q^\mathsf Td\) and \(c=Q^\mathsf Tb\). Equation (2) **predicts** the full column of \(D\) at \(e\) in terms of the measured column,
\[
       p(\omega)=a_D(\omega,e)=e^{ik(\omega-e)\cdot c}f(Q\omega).
\]
The reciprocal row and (1) must accept this prediction. They give two tests on the proposed motion, both using only measured data,
\[
\begin{split}
 f(-Qd)&= e^{ik(d+e)\cdot c}f(-e), \tag{3}\\
 0&=e^{ikd\cdot c}f(Qd)+e^{ike\cdot c}\overline{f(e)}
       +\int_{S^{n-1}}e^{ik\omega\cdot c}\overline{f(\omega)} f(Q\omega)\,d\sigma(\omega).
       \tag{4}
\end{split}
\]
The first is reciprocity at receiver \(-d\). The second is (1) multiplied by \(e^{ike\cdot c}\). Violation of either rules out the congruence. These conditions also test whether a single compatible candidate can have a specified rigid symmetry by taking \(QD+b=D\). Passing both is only a necessary condition.

In the plane let \(R_t\) be rotation through \(t\). Define the real analytic periodic function
\[
    B(t)=|f(-R_t d)|^2-|f(-R_{-t}d)|^2 .
\]
Every proper relative rotation of compatible congruent candidates is a zero of \(B\), whatever their relative translation. If \(B\) is not identically zero, the allowed angles form a finite set found directly from the first column. In particular a nonzero receiver derivative of \(|f|^2\) at \(-d\) makes \(B'(0)\ne0\), ruling out **every sufficiently small nonzero relative rotation, with any translation**. A pure translation is also impossible unless it is zero: its phase in (2) must be one on the nonempty open set where \(f\ne0\). A nonempty soft obstacle always scatters a single traveling plane wave since that incident field has no zero on its wall. Noncircular sound-soft examples with the nonzero measured backscatter slope are constructed in the [perturbed-disk calculation, §2](../Schiffer_Ansh/scratchpad/soft-backscatter-slope-and-conformal-moments.md). The test does not require knowing either candidate or its location.

For any fixed planar rotation \(Q\) through an angle different from \(0,\pi\), equations (3)–(4) can also restrict the **translations to a computable finite set of exact-test roots in an enclosing ball**. Assume the two samples in (3) are nonzero and at least one of \(f(Qd),f(e)\) is nonzero. Their magnitudes in (3) must match, and its phase fixes \((d+e)\cdot c\) modulo \(2\pi/k\). In a bounded ball this leaves finitely many parallel lines \(c=c_0+s(d-e)\). On each line, the first two terms of (4) are exponentials of opposite distinct frequencies \(\pm k(1-d\cdot e)\), with at least one nonzero coefficient. The integral tends to zero as \(|s|\to\infty\): pushing its smooth density on the circle forward by \(\omega\mapsto\omega\cdot(d-e)\) gives an \(L^1\) density, including its integrable endpoint singularities. A nonzero sum of two such exponentials cannot tend to zero (take its squared mean). Thus the left side of (4) is a nonidentically zero entire function of \(s\), and has only finitely many real roots on each bounded closed line segment. A common enclosure \(B_R\) for the candidates gives \(|c|=|b|\le2R\) by applying the isometry to their material centroids. A data-dependent enclosure is available in the finite-list proof. This is an exact root characterization; it gives neither a uniform root bound nor an algorithm with a certified numerical stopping tolerance. [Common enclosure](../Schiffer_Ansh/scratchpad/finitely-many.md)

For a half-turn the phase constraint (3) loses its translation component, and zeros at the sampled receivers can also remove constraints. For an unrestricted pair with no prescribed rigid relation (2) predicts no second column. The derivative and congruence tests leave the general deterministic one-wave question open.

As a check of the phase signs in (3)–(4), take a sound-soft disk of radius \(0.85\), center \((0.37,-0.52)\), \(k=1.3\), incidence angle \(0.24\), and rotation angle \(0.83\) radians. Use the disk's Fourier multipliers \(S_m-1=-2J_m(kR)/H_m^{(1)}(kR)\), orders \(|m|\le16\), and 256 uniformly spaced angular samples. For rotation about the disk center the absolute residuals were below \(2.3\times10^{-16}\) in both identities. Adding \((0.7,-0.5)\) to the translation of that rigid motion changed the respective residuals to \(0.1872\) and \(0.5027\).
