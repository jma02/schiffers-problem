# A cubic angular transition for the threefold Laurent obstacle

Fix a positive frequency \(k\), an incident unit direction \(d\), and the planar soft wall parametrized by \(f(t)=t+b/t^2\) on the unit circle, \(0<|b|<1/2\). This is the full regular exterior-univalence range: distinct \(t,u\) of modulus at least one cannot have equal images, since the difference equation would give \(1=b(t+u)/(t^2u^2)\). At and beyond \(1/2\) a critical point belongs to the closed exterior. Put \(g(s)=s+\bar b/s^2\), \(d_\pm=d_x\pm i d_y\), and
\[
 R=e^\rho,\qquad t=Rw,\quad s=R/w,\quad Q=|R|,\quad
 B=\max(|w|,|w|^{-1}),\quad D=(d_-f(t)+d_+g(s))/2.
\]
Use the physical total field \(U\) and \(W=U-\exp(ikD)\), analytically continued on the log-radius cylinder \((\rho,w)\in\mathbb C\times\mathbb C^*\). Write \(U^\#(\rho,w)=\overline{U(\bar\rho,1/\bar w)}\) and similarly for \(W^\#\). Periodicity in angle and continuation on the logarithmic characteristic cover follow from the finite Fourier band of the coefficient [in the annular double](annular-double.md).

**Theorem.** For each \(0<\beta<\pi/4\) there is \(c_*>0\), depending on \(b,k,\beta\), such that every irreducible component of \(U=U^\#=0\) on which \(\rho\) is nonconstant has points
\[
 |\Im\rho|<\beta,\qquad \Re\rho\longrightarrow+\infty,\qquad
 B\ge c_* Q^3 .
\tag{1}
\]
On every far angular region \(B\le Q^{3-\delta}\) with fixed \(\delta>0\), the simultaneous zeros instead obey a shrinking relative cone about the real values of \(R[(d_-w+d_+/w)/2-1]\). The exact physical phase has additional forward lifts on the cubic scale. The global outgoing estimate used for disks and ellipses fails here for the actual scattering field, even after projecting to the exact incident phase. These statements do not exclude a component entering the cubic region.

## Experiment 1. Estimate the angular order of the total field

On real \(\mu=\log|t|\ge0\), the PDE in conformal coordinates is \(U_{\mu\mu}+U_{\theta\theta}+VU=0\), with
\[
 V=k^2\{e^{2\mu}+4|b|^2e^{-4\mu}
       -2\bar b e^{-\mu}e^{3i\theta}-2b e^{-\mu}e^{-3i\theta}\}.
\]
The physical total field is uniformly bounded over this closed exterior by radiation, continuity up to the true wall and the bounded incident wave. For any \(L\ge1\), extend \(U\) oddly and \(V\) evenly to \([-L,L]\). They satisfy the folded PDE weakly, so the angular Fourier coefficients \(u_j\) solve the scalar Dirichlet Green equations on this interval with their actual bounded endpoint values. The folding is used only for a trace estimate. The diagonal potential is bounded by \(Ce^{2L}\) and the two nondiagonal Fourier coefficients are bounded by \(C\) independently of \(L\).

Fix \(0<\alpha<1\). Let \(H_K\) be the supremum of
\[
 e^{\alpha (L-|\mu|)\min(|j|,K)}|u_j(\mu)|
\]
over all \(\mu,j\), finite for each cutoff \(K\). For \(n=|j|\ge1\) the endpoint interpolation is bounded by \(C e^{-n(L-|\mu|)}\), and the Green kernel by \(e^{-n|\mu-\mu'|}/(2n)\). Moving the weight in \(\mu\) costs at most \(e^{\alpha n|\mu-\mu'|}\). A shift of \(j\) by three costs at most \(e^{3\alpha L}\). Thus the weighted value for mode \(j\) is at most
\[
 C+C_\alpha n^{-2}(e^{2L}+e^{3\alpha L})H_K .
\]
For \(n\ge J=C'_\alpha\max(e^L,e^{3\alpha L/2})\) the last term is at most \(H_K/2\). All smaller modes are bounded by \(C e^{\alpha L J}\). Taking the supremum and passing \(K\) to infinity gives \(H_K\le C'e^{\alpha L J}\) uniformly in \(K\).

For any \(0<\gamma<2/3\), choose \(\alpha<1,\sigma>0\) with \(\gamma<\alpha\sigma<2/3\) and \(\sigma<1\). Use \(L=\sigma\log(n+2)\) for the \(n\)-th bound. Then \(J=O(n^\kappa)\) for some \(\kappa<1\). On every compact physical radial interval the negative term \(-\alpha Ln\) in \(\log|u_{\pm n}|\) dominates \(\alpha L J+O(n)\). The result is
\[
 |u_{\pm n}(\mu)|\le C^{n+1}/(n!)^\gamma .
\tag{2}
\]
The same bound holds for the Fourier coefficients of \(q=U_\mu(0,\cdot)\): integrate the scalar ODE for \(u_j''\) on \([0,1]\) using (2) for \(j,j\pm3\) and the bounded potential there. Polynomial factors in \(n\) are absorbed in \(C^{n+1}\). In particular fix any \(a\in(3/2,2)\). Summation of (2) gives
\[
 \log^+|q(\tau)|\le C(1+\max(|\tau|,|\tau|^{-1})^a),
\tag{3}
\]
and the same estimate for \(U(\mu,w)\) for fixed real \(\mu\ge0\) with \(\tau=w\). For example summation follows by Stirling, splitting at a sufficiently large fixed multiple of \(|\tau|^{1/\gamma}\) when \(|\tau|\ge1\), and taking \(\gamma=1/a\).

The exact characteristic formula is
\[
 U(t,s)=\frac12\int_{1/s}^t q(\tau)\,
 J_0\!\left(k\sqrt{(f(t)-f(\tau))(g(s)-g(1/\tau))}\right)\frac{d\tau}{\tau}.
\tag{4}
\]
Integrate along the path between the chosen logarithms. The Bessel kernel is entire in the product. The identity \(4\partial_X\partial_Y J_0(k\sqrt{XY})=-k^2J_0(k\sqrt{XY})\) verifies the pulled-back PDE. In the mixed derivative the upper-end term from the first \(t\) derivative is independent of \(s\), and the lower-end kernel \(t\) derivative vanishes. At \(ts=1\) the value is zero and \((t\partial_t+s\partial_s)U=q\), which proves (4) by analytic Cauchy uniqueness. On a compact complex \(\rho\)-set take \(\log\tau=\log w-\rho+2\lambda\rho,\ 0\le\lambda\le1\). For \(|w|\ge1\), the two differences in the Bessel product are \(O_K(B)\) and \(O_K(B^2)\). For \(|w|<1\) their roles reverse. The kernel bound \(e^{k\sqrt{|XY|}}\) and (3) extend the angular estimate to
\[
 \log^+|U(\rho,w)|\le C_K(1+B^a),\qquad \rho\in K\Subset\mathbb C.
\tag{5}
\]

**What worked.** The large diagonal coefficient and bounded off-diagonal coefficients cost different amounts in the weighted Green estimate. This gives angular order at most \(3/2\) for the physical total field at each compact radius, in the sense of the infimum of growth exponents.

**What failed.** Charging the factor \(e^{2L}\) to every Fourier shift loses the strict improvement over order two. Folding the metric gives the trace estimate, but the folded metric cannot be used for the analytic continuation in (4).

## Experiment 2. Detect when the physical phase ceases to normalize radiation

For any fixed real \(R\ge1\), take \(w=B e^{i\psi}\) with \(i d_+\bar b e^{2i\psi}=|b|\). As \(B\to\infty\),
\[
 \log |\exp(ikD)|\sim \frac{k|b|}{2R^2}B^2.
\]
By (5), \(W=-\exp(ikD)(1+o(1))\) on this ray. For the exact normalized phase \(p_R=(D-R)/R\) one obtains
\[
 \lim_{B\to\infty}\frac{\log|e^{-ikR}W|}{|p_R|}=kR .
\tag{6}
\]
Thus a bound \(C R^{-1/2}\exp(C(1+|p_R|))\) cannot hold on every far angular fiber with \(C\) independent of \(R\). Even a linear coefficient \(o(R)\) in the exponent fails.

There is a separate obstruction at the normalization value itself. The equation \(D=R\) has two bounded roots tending to \(w=d_+\), counted with multiplicity, together with
\[
 w\sim -\frac{d_-}{d_+\bar b}R^3,\qquad
 w\sim -\frac{d_-b}{d_+}R^{-3}.
\tag{7}
\]
Indeed the phase is the Laurent polynomial \(2D=d_-Rw+d_+R/w+d_-b R^{-2}/w^2+d_+\bar b R^{-2}w^2\). Rescaling \(w\) by \(R^3\) or \(R^{-3}\) gives a simple limiting root at the displayed nonzero constant. In the compact annulus the limiting equation has a double root at \(d_+\). Radiation near this physical forward direction controls only the bounded lifts.

**What worked.** Equation (6) gives a counterexample to the all-angle estimate using the prescribed physical scattering solution for every permitted nonzero \(b\).

**What failed.** Substituting the physical phase for the angle neither restores the uniform estimate nor identifies all four forward lifts with the known physical forward direction.

## Experiment 3. A common-zero cone through the subcubic region

Use \(\rho=x+iy,\ |y|\le\beta,\ x\to+\infty\). In the outer region \(B\le cQ\), take \(c>0\) sufficiently small and a fixed real contour enclosing the true obstacle for the usual outgoing Green representation with its bounded Cauchy layers. For all points \(z\) on this contour,
\[
 (f(t)-z)(g(s)-\bar z)=R^2(1+O(B/Q)+O((B/Q)^3)).
\]
Both characteristic variables lie on their exterior sheets. The square root issued from \(R\) equals \(R+O(B)\); the small relative disk about 1 prevents winding in continuation from \(|w|=1,\rho\) real. Hankel asymptotics on a slightly enlarged sector, also for the first derivative in a layer kernel, give
\[
 |e^{-ikR}W|+|e^{ikR}W^\#|\le C Q^{-1/2}e^{CB}.
\tag{8}
\]
In fact any polynomial factors in \(B\) from the normal derivative are absorbed in \(e^{CB}\). [Fixed-order Hankel estimates](https://dlmf.nist.gov/10.17)

For the mixed region first let \(t\) be large and \(s\) be bounded, including \(s\to0\), keeping principal angular logarithms of \(w\) so the individual arguments of \(t,s\) are uniformly bounded. Choose a large positive fixed \(T\) beyond the characteristic images of the enclosing contour. The physical Green representation at \(s=T\) yields
\[
 \log^+|W(t,T)|\le C(1+\sqrt{|t|}).
\]
Here use paths consisting of a radial segment from \(T\) and an arc of bounded argument, staying exterior. The Hankel argument is \(O(\sqrt{|t|})\), stays away from zero, and has only bounded winding. On these finitely many angular sheets its exponential growth is bounded by \(e^{C\sqrt{|t|}}\), including its first derivative. At \(t=T\) use (4). For small \(s\) the path from \(1/s\) to \(T\) may be chosen of log length \(O(1+|\log|s||)\) in \(c'\le|\tau|\le C(1+1/|s|)\). The two factors in the kernel have sizes at most \(C(1+1/|s|)\), \(C(1+1/|s|^2)\). Therefore
\[
 \log^+|U(T,s)|\le C(1+|s|^{-a}),\qquad
 \log^+|W(T,s)|\le C(1+|s|^{-2}).
\]
All these constants are uniform on bounded individual logarithmic arguments and any fixed bounded range of \(|s|\). Interpolate the two boundary values by integrating \(4W_{ts}=-k^2 f'(t)g'(s)W\) on the corresponding Goursat product of paths from \(T,T\). Their lengths measured by \(|df|,|dg|\) are respectively at most \(C(1+|t|),C(1+|s|^{-2})\). On the entire paths the axes obey the same bounds as the endpoints up to a fixed constant, by the radial-segment and bounded-arc construction. At iteration \(j\), ordered integrals contribute at most \((k^2L_tL_s/4)^j/(j!)^2\). The sum is at most \(e^{k\sqrt{L_tL_s}}\). The same argument covers an outer \(s\) and an inner \(t\): the boundary trace on the latter axis follows from (4) taking \(\tau\) between \(1/T\) and \(t\) and interchanging the bounds on the two factors. These estimates apply to the reflected incoming field by conjugating and exchanging \(t,s\). Consequently for \(B\ge cQ\)
\[
 \log^+|W|+\log^+|W^\#|
 \le C[1+\sqrt{QB}+(B/Q)^2+B^{3/2}/\sqrt Q].
\tag{9}
\]

Let \(v=(d_-w+d_+/w)/2-1\), \(F=kRv\). Then \(B\asymp1+|v|\) uniformly, and \(|k(D-R)-F|\le C B^2/Q^2\). At a simultaneous zero, (8) bounds \(e^{|\Im(k(D-R))|}\) by its right-hand side. Hence \(B\ge c'\log Q\) and \(|\Im F|/|F|\le C/Q\) in the outer region. When \(cQ\le B\), (9) bounds \(e^{k|\Im D|}\) after exponentiating its right-hand side. Subtracting \(kR\) and comparing phases gives, consistently on both regions, the far-strip implications
\[
 B\ge c'\log Q,\qquad
 \frac{|\Im F|}{|F|}
 \le C\left[\frac1B+\frac1{\sqrt{QB}}+
              \sqrt{\frac{B}{Q^3}}+\frac{B}{Q^3}\right]
 \quad(B\ge cQ).
\tag{10}
\]
In particular all simultaneous zeros with \(B\le Q^{3-\delta}\) obey \( |\Im F|/|F|\le C_\delta Q^{-\min(1,\delta/2)}\).

**What worked.** The mixed-derivative equation compares a continued exterior characteristic with an interior characteristic. The geometric mean of the two path lengths gives precisely the \(B^{3/2}/\sqrt Q\) term.

**What failed.** At \(B\) comparable to \(Q^3\), both the interior-axis exponential and the mixed propagation can match the leading linear phase. The relative cone estimate loses its small parameter there.

## Experiment 4. Rule out components confined below a fixed cubic multiple

Project the putative component by the finite proper holomorphic map \((\rho,w)\mapsto(\rho,v)\), and give its image \(\mathcal C\) reduced multiplicity. It is an irreducible closed analytic curve with discrete angular fibers. An entire ambient divisor in \(v\) containing it is
\[
 A(\rho,v)=e^{-2ikR}U(\rho,w)\,U(\rho,d_+^2/w).
\]
The product descends through both angular branch values by holomorphic symmetry. The preimages of any \(v\) have the same \(B\). For the forward value \(v=0\) the only preimage is the double point \(w=d_+\). There \(D=R+O(Q^{-2})\), and (8) gives \(A(\rho,0)=1+O(Q^{-1/2})\) on the far strip. Its zeros in the entire base form a discrete set \(Z\). Compact-base angular log growth of \(A\) is \(O_K(1+|v|^a)\) by (5). For any integer \(p>a\) the moments
\[
 S_p(\rho)=\sum_{(\rho,v)\in\mathcal C}v^{-p}
\]
with local fiber intersection multiplicity are holomorphic on \(\mathbb C\setminus Z\). Indeed Jensen for \(A(\rho,v)/A(\rho,0)\) gives the compact-base counting bound \(O_K((1+T)^a)\) in \(|v|\le T\). The [holomorphic trace proof](sphere-complex-trace.md) applies verbatim with that exponent: after a radius-\(T\) rescaling the positive-log bound is \(O_K(T^a)\), positivity of the circular mean bounds the absolute-log integral by the same order, and the rescaled divisor-current cutoff error is \(O_K(T^{a-p})\).

There is the sharper uniform count
\[
 \#\{(\rho,v)\in\mathcal C:\ |v|\le T_1\}\le C Q T_1,
 \qquad 1\le T_1\le Q^3.
\tag{11}
\]
On \(|v|\le2T_1\) we have \(B\le C(1+T_1)\). The incident term in \(e^{-ikR}U\) has positive log at most \(C[QT_1+(T_1/Q)^2]\). Formula (8) in the outer region, or (9) and the normalizing factor \(e^{-ikR}\) outside it, bounds the remaining term by the same \(O(QT_1)\) on this range, since \(T_1^{3/2}/\sqrt Q\le QT_1\) and \((T_1/Q)^2\le QT_1\). Apply Jensen at radius \(2T_1\), using the forward lower bound.

Suppose all the component's points in a far strip \(x>X, |y|<\beta\) satisfy \(B<c_* Q^3\). Fix \(p=4\). By (10), every \(F^{-4}\) lies in the positive-real cone of aperture at most \(C(\sqrt{c_*}+Q^{-1})\), provided \(c_*\) is small and \(X\) large. The holomorphic trace \(T(\rho)=(kR)^{-4}S_4(\rho)\) lies in that same closed cone. Since all points satisfy \(c'\log Q\le |v|\le C c_* Q^3\), (11) and a dyadic decomposition imply
\[
 |T(\rho)|\le C Q^{-3}(\log Q)^{-3}.
\tag{12}
\]
If \(T\) is nonzero somewhere then it has positive real part everywhere on that strip by the harmonic minimum principle and the cone bound. Its principal logarithm has harmonic argument of absolute value at most \(C(\sqrt{c_*}+e^{-x})\). On a disk of radius \(\beta/2\) about each large real \(x\), the gradient estimate for that argument and the Cauchy–Riemann equations yield
\[
 |\partial_x\log|T(x)||\le C_\beta(\sqrt{c_*}+e^{-x}).
\]
Choosing \(c_*\) smaller if necessary makes the fixed term less than one. Integrating gives \(\log|T(x)|\ge -x-O(1)\), contrary to (12). Hence \(T\) vanishes on the strip. Strict positivity of each allowed summand's real part forces all corresponding fibers to be empty.

Now all \(S_{4+2j}\), \(j\ge0\), vanish there, hence on the connected base \(\mathbb C\setminus Z\). For each such \(\rho\), the normally convergent meromorphic sum \(\sum v^{-4}/(1-z/v^2)\) has all those Taylor coefficients at zero. Its residue at each possible distinct value \(v_0^2\) equals \(-m/v_0^2\) for a positive aggregate multiplicity \(m\). An identically zero function cannot have this pole. All fibers over \(\mathbb C\setminus Z\) are therefore empty, contradicting the open mapping theorem for the nonconstant base projection on the normalization. This proves (1).

**What worked.** A sufficiently small fixed cone opening bounds the exponential rate of decrease of a holomorphic trace via the strip gradient estimate. The Jensen calculation supplies a strictly faster rate, so the angular confinement assumption already fails at a fixed positive fraction of the cubic scale.

**What remains.** A common-zero component entering the cubic region is consistent with this argument. In particular the conclusion asserts existence of complex base points in the strip, with no claim that these points lie at real \(\rho\). Ruling out the interior characteristic sheets at that scale is still necessary for an arbitrary-rival theorem for this family.

## Experiment 5. Read cubic escape as a test on algebraic branches

Suppose in addition that the map \((\rho,w)\mapsto(t,s)\) sends the common-zero component into an algebraic curve. On its compact normalization the sequence in (1) accumulates at a puncture. Pass to one of the two cases \(|w|\ge1\) or \(|w|\le1\). In the first case \(t\) tends to infinity and \(s\) tends to zero, since \(|t|=QB\), \(|s|=Q/B\). If their respective pole and zero orders are \(h,j>0\), comparison of \(|ts|=Q^2\to\infty\) gives \(h>j\). The cubic inequality reads \(1/(|t|\,|s|^2)\ge c_*\), which implies \(2j\ge h\). Thus this selected algebraic branch must have
\[
        h/2\le j<h .
\]
In physical coordinates the outer characteristic \(f(t)\) has pole order \(h\) and the inner characteristic \(g(s)\) has order \(2j\), lying in \([h,2h)\). In the second case the two characteristics exchange roles. If there is no such mixed puncture on the selected algebraic lift of a rival arc with varying \(\rho\), that arc is excluded. For an algebraic lift defined by relations on a physical arc, their pullbacks vanish on the complex common-zero component containing the continued arc by the identity theorem.

**What worked.** All the required pole orders can be read from a Puiseux parametrization, even when the projective plane model is singular.

**Where it stops.** The exact transition \(2j=h\) survives the test. A point with both physical coordinates having the same pole order can realize that case.
