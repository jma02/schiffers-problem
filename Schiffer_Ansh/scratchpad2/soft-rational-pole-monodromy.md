# A sound-soft rational chart can have infinitely many real continuation sheets

This is a research proof awaiting independent review.

Let \(0<p<1\) be real and \(0<|c|<(1-p)^2\). The actual sound-soft host with exterior chart
\[
                        f(w)=w+\frac{c}{w-p}                         \tag{1}
\]
has the following property at each prescribed incident direction. Outside a countable set of positive frequencies, analytic continuation of its plane-wave total around the inner pole \(p\) gives infinitely many distinct real parameter-plane germs. The parameter already resolves both algebraic sheets of \(f^{-1}\). An exterior map of rational degree two therefore does not by itself supply the global native continuation used for finite Laurent ovals. The map is regular and injective on the closed exterior by its divided difference \(1-c/((w-p)(w'-p))\).

## 1. Reflection and its first frequency correction

Write \(V_k(w)\) for the physical total on the exterior parameter plane, continued inward from the Dirichlet rim. Fix an inward path from a wall point to an interior regular base point that avoids \(0,p\), followed by \(m\) turns of a small circle about \(p\) missing zero. The returned germ, including its spatial derivatives, exists and is real analytic in \(k>0\) for each fixed number of turns. We recall the path construction below. The comparison
\[
         \widehat V_k(w)=-V_k(1/\bar w)\quad (0<|w|<1)
\]
is single valued on the punctured inner disk, using solely the physical exterior. The two functions have the same value and first derivatives at the true rim. Set \(H(w)=f^\#(1/w)=1/w+\bar c\,w/(1-pw)\). Their potentials in \(-\Delta\) are respectively \(k^2|f'|^2\) and \(k^2|H'|^2\).

There exists a complex normalization \(L_k\sim\log(1/k)\) such that \(L_kV_k\to\log|w|\) uniformly with first derivatives on fixed physical exterior-plus-wall collars. This is the [planar soft static limit](../scratchpad/soft-exterior-pointwise-low-frequency.md), with \(L_k=2\pi a_k\) in that notation; the normalized Green function with pole at infinity is \(\log|w|\) in exterior conformal coordinates. On every fixed developed path above,
\[
  \frac{L_k}{k^2}(V_k-\widehat V_k)\longrightarrow Y,\qquad
  \Delta Y=(|H'|^2-|f'|^2)\log|w|,\qquad
                    Y=\partial_rY=0\quad(|w|=1).                  \tag{2}
\]
The limit concerns each fixed return separately. A lower-order expansion of the true unknown pressure is unnecessary because the reflected comparison cancels its Cauchy data exactly.

Here are details for the continuation and limit. Introduce independent characteristic variables \(x,y\) with physical slice \((x,y)=(w,1/\bar w)\). In these variables \(G_k(x,y)\) has equation
\[
 (G_k)_{xy}=k^2 q(x,y)G_k,\qquad q(x,y)=-f'(x)H'(y)/4,\qquad G_k(s,s)=0 .
\]
On the independent exterior quadrant (\(x\) exterior, \(y\) interior), both characteristic factors of every physical layer kernel stay off their source contours. The compact-path logarithmic and Bessel expansions of that kernel with the fixed physical density give \(L_kG_k\to(\log x-\log y)/2\) on the chosen continued exterior products. Indeed the layer density is \(-\mu/a_k+O(k)\) in \(L^2\); after the constant terms cancel, the limiting equilibrium log layer is the holomorphic determination of the Green potential, equal to this expression by the identity theorem from the real exterior. The remainder on each fixed compact exterior product is \(O(k(1+|\log k|)^2)\). Logarithms follow the chosen path branches. Endpoints on the wall use first a compact analytic wall bidisk and then a characteristic-edge rectangle from a nearby strictly exterior pair. The bidisk convergence follows from analytic homogeneous Dirichlet boundary estimates with constants uniform at small \(k\), using the uniform exterior bound and uniqueness of the normalized real limit.

For clarity, the finite continuation construction works on any two fixed reciprocal paths \(\gamma,\widehat\gamma=1/\bar\gamma\) from the initial wall point, allowing repeated winding and subdividing in path parameter at corners. The edges \(G_k(a,\gamma(v))\) and \(G_k(\widehat\gamma(u),a)\) are obtained from the exterior products by a short anchoring rectangle. For the first path square write \(g(v)=G_k(a,\gamma(v))\) and \(Q(u,v)=q(\gamma(u),\gamma(v))\gamma'(u)\gamma'(v)\) for \(u\le v\), extending it symmetrically across the diagonal. The Volterra solution with left edge \(g(v)\), bottom edge \(-g(u)\), and this symmetric kernel is antisymmetric, so has zero diagonal. On \(u\le v\) it is the true Dirichlet development: the left edge and zero diagonal give uniqueness there by the same odd reflection applied to the difference. Continue to the opposite triangle with the true unreflected coefficient and the diagonal Cauchy data just computed. This is the Volterra Cauchy solution, using \(G_k=0\) and its known difference of the two first derivatives on the diagonal. The corresponding construction along \(\widehat\gamma\) supplies the missing cross edge. The ordinary characteristic rectangle now gives \(G_k(\gamma(u),\widehat\gamma(v))\), including the desired inward physical germ. The argument is the [rational path construction](../scratchpad/rational-map-infinite-monodromy.md) with antisymmetric rather than symmetric diagonal reflection. Every operation takes place on fixed finite intervals. The iterated integrals converge with factorial majorants and give the corresponding locally holomorphic endpoint germs by the ordered path integrals. They depend continuously on the edge data and analytically on \(k^2\) in the coefficients. Hence the normalized leading term \((\log x-\log y)/2\) propagates to every activated compact triangle and rectangle in this argument, also for repeated turns along a fixed path.

To justify the difference quotient in (2), in the common developed chart take
\[
 T_k=L_k(G_k(x,y)+G_k(y,x))/k^2 .
\]
It and both first derivatives vanish identically on the developed diagonal, because the sum of the two first derivatives of \(G_k\) is the derivative of its zero diagonal. Its characteristic equation has source
\[
 (T_k)_{xy}=k^2 q(x,y)T_k+
                (q(y,x)-q(x,y))L_kG_k(y,x).
\]
The previously constructed normalized last factor has a limit on the fixed ordered triangular contours between the two characteristic feet, through the starting point. The Volterra Cauchy solution with zero data therefore converges there and in small endpoint charts, also in its first derivatives. On the real inner slice this is (2), either by the two physical Laplacian equations or direct conversion of the mixed derivative. This comparison uses the same developed paths in the two transposed variables, so their values coincide on their common diagonal. On the endpoint real slice the transposed term is precisely the single-valued physical reflected value.

## 2. A nonzero derivative period

For \(F=f,H\), choose local primitives \(A_F'\!=F'\log w\). The real particular solution
\[
        P_F=\tfrac14\Re(A_F\bar F),\qquad
                          \Delta P_F=|F'|^2\log|w|
\]
follows by the Wirtinger derivatives. Thus \(Y=P_H-P_f+\Re B(w)\) locally, with \(B\) holomorphic. For a function \(A\) use \(A^*(w)=\overline{A(1/\bar w)}\) by continuation from the wall. There \(f^*=H,\ H^*=f\). The zero first derivative in (2) gives
\[
 4B'= -\big(A_H'f+A_H^*H'-A_f'H-A_f^*f'\big).                  \tag{3}
\]
Also \((A_H^*)'=-A_f'\) and \((A_f^*)'=-A_H'\), using reciprocal log branches on the initial wall patch. Around one positive loop about \(p\) missing zero, \(A_H\) has no period and
\[
 \Delta_{\rm loop}A_f=\alpha
       =2\pi i\,{\rm Res}_p(f'\log w)
       =-2\pi i\,{\rm Res}_p(f/w)=-2\pi i\,c/p\ne0 .
\]
Equation (3) gives \(4\Delta_{\rm loop}B'=\alpha H'\). Since \(8\partial_wP_f=A_f'\bar f+\bar A_f f'\), the derivative period is
\[
         8\partial_w\Delta_{\rm loop}Y
                  =\alpha H'-\bar\alpha f'.                       \tag{4}
\]
This meromorphic function is nonzero: \(f'\) has a second-order pole at \(p\) and \(H'\) is regular there. The right side for \(m\) turns is \(m\) times (4). Pick the interior base point close enough to \(p\) that (4) is nonzero. By (2), for each positive \(m\) the corresponding true derivative period is nonzero for all sufficiently small \(k>0\), with a threshold allowed to depend on \(m\) and \(d\). Its value is analytic in real \(k>0\); its zero set is discrete. Outside their countable union no positive power of the loop fixes the original germ. Distinct iterates coincide only if a positive power fixes it, by reversibility of continuation. This proves the assertion without drawing any sample frequency or direction.

## 3. A constraint on buried rival material

Fix \(d\). Outside a countable set of positive \(k\), any equal-data strictly buried \(K\) has a connected component of \(f^{-1}(K)\) whose filled planar hull contains **both** marked parameter points \(0,p\). The filled hull of a planar continuum consists of that continuum and the bounded components of its complement.

In fact the same period calculation applies to every based loop in the punctured inner disk with winding \(n_0=0\) about 0 and winding \(n_p\ne0\) about \(p\), starting in the rim germ. Integration by parts with the continued log gives \(\oint f'\log w=-\oint f/w=-2\pi i\, n_p c/p\), and \(\oint H'\log w=-\oint H/w=0\). Thus (4) is still a nonzero germ. The fixed-path construction gives a discrete frequency exception for each such loop class: take a small point of the returned germ where (4) is nonzero, or a nonzero Taylor coefficient at its base point. Only countably many classes occur; their representatives may all be fixed before considering the rival. For paths beginning exactly at the rim use a small regular collar to choose the inner base germ. Homotopies avoiding the two punctures preserve the analytic continuation by the path construction and the monodromy theorem.

If \(K\) matches, a rooted inner loop avoiding \(f^{-1}(K),0,p\) must return to the same physical germ \(U_K\circ f\). The true rim has an entire free collar by strict burial, so its near-rim circle winds once about both marks and fixes the starting germ. Appending the appropriate number of its reverse turns removes any winding at 0. Thus all rooted free inner loops must have \(n_p=n_0\) at the frequencies under consideration.

The entire compact set \(f^{-1}(K)\) lies in the open unit disk by exterior conformality. It has finitely many connected components. Over the interior of each of the finitely many physical Jordan components each open preimage component maps properly onto the physical interior, so each includes a preimage of one fixed interior point. Those finitely many component closures exhaust the whole closed preimage by openness of \(f\). The filled hulls of its outermost connected components are disjoint: one of two disjoint continua lies entirely in one complementary component of the other; if their hulls meet they are nested. If either marked point were in the unbounded complement of all these hulls, a small loop about just that mark could be linked to the free rim. If the marks lay in distinct outermost hulls, there likewise exists a rooted free loop surrounding just one of them. For example thicken the selected compact full hull by small mesh squares and take the outside boundary, with a small exterior offset. For sufficiently small mesh this separates the other mark and other disjoint outermost hulls: each has a path to infinity avoiding the selected hull with positive clearance, and the finite collection fits in the open complement. The loop and its access may stay inside the unit circle since the preimages are compactly contained there. Either alternative violates the winding identity. Consequently the two points lie in the same outermost filled hull. This condition concerns material under the true map; it does not assert that \(f(0)\) individually belongs to \(K\).

**What worked.** Subtracting the physically known odd circle reflection before dividing by \(k^2\) removes every unknown next-order boundary datum. A simple pole then gives a nonconstant harmonic period detectable in the derivative. The Neumann rational example uses a different static expansion and a constant-value period.

**Where it stops.** Infinite real continuation monodromy obstructs an unconditional transfer of the compact single-sheet proof to rational charts. It does not give two different physical obstacles with the same wave. Selected accessible branches and bounded comparison contours can still certify individual rational hosts.
