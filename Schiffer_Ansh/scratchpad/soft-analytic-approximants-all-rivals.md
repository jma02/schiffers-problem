# Analytic planar walls identifiable at each single wave throughout a finite band

Fix \(K_0<\infty\) and a smooth bounded planar sound-soft obstacle with connected exterior. In every neighborhood of this obstacle in the smooth boundary topology there is a real-analytic obstacle, with the same number of components, for which **each individual incident direction and each individual frequency \(0<k\le K_0\) determine the obstacle against every admissible sound-soft rival**. The approximating boundaries admit finite Laurent parametrizations. One can preserve strict convexity if the starting components have strictly positive curvature. No regularity bound on rival curvature, reach, diameter or component count is imposed beyond admissibility.

A separate part of the proof does not require an exterior genericity argument. For *any* fixed collection of disjoint regular Laurent ovals, an explicit sequence of arbitrarily small high-order coefficients produces ovals with **no proper buried soft rival** throughout a prescribed finite positive band and all incident directions. These statements identify the constructed shapes. They leave the specific unmodified starting shape undecided. Constants controlling how large the harmonic order must be depend on the starting maps and frequency band.

## 1. Add one small negative Laurent coefficient per component

For each Jordan component fix a normalized finite Laurent map \(g(t)=a t+b_0+\sum_{\ell=1}^p b_\ell t^{-\ell}\), regular and univalent on the closed exterior of the unit circle. Choose a large integer \(P>\max(8,r+2)\), where \(r\) is the greatest boundary derivative controlled by the chosen smooth neighborhood. For all sufficiently large integers \(m\) take
\[
       f_m(t)=g(t)+m^{-P}t^{-m}.
\]
The same formula can be used on every component in its own coordinates. The walls converge to their initial walls in \(C^{P-1}\). Their boundary circles remain embedded and pairwise disjoint. Their maps are conformal exterior charts: in addition to boundary regularity, the argument principle for \(f_m(t)-z\) on the exterior, using the simple pole at infinity and the positively oriented boundary image, counts exactly one exterior preimage of exterior points and zero of interior points. Local uniform regularity also holds up to the circle. The resulting solids keep their topology under small normal graphs.

In the local exterior coordinates \(t=e^{s+i\theta}\) write \(U_m\) for the *actual* total field with incident wave \(e^{ikd\cdot x}\), composed with \(f_m\). For \(0\le s\le s_0\), a fixed small \(s_0\) works for all components. The other obstacles lie outside these collars. In this cylinder
\[
  U_{ss}+U_{\theta\theta}+V_m(s,\theta)U=0,\quad U_m(0,\theta)=0,\qquad
  V_m=k^2|e^{s+i\theta} f'_m(e^{s+i\theta})|^2 .
\]
Let \(q_g=\partial_s U_g(0,\cdot)\) for the **full original configuration**. Throughout a compact band \(I\subset(0,\infty)\), uniformly for all incident directions, the physical functions \(U_m\) and their derivatives through order three converge to \(U_g\) on a slightly smaller closed exterior collar. To see this, identify the varying fluid domains by smooth collar maps equal to the identity on a large measuring circle. The exact outgoing Dirichlet-to-Neumann condition there gives an invertible truncated exterior problem, with inverse bounded on the compact set of parameters. The pulled-back coefficients converge with the required derivatives. The resolvent identity gives \(H^1\) convergence, and elliptic boundary estimates with zero Dirichlet data give the stated convergence on smaller collars. Composition with the chosen charts has the same convergence. In particular for every \(L_m\downarrow0\),
\[
  B_m(\theta):=U_m(L_m,\theta)/L_m\ \longrightarrow\ q_g(\theta)
          \quad\hbox{in }C^2(S^1)\ \hbox{and in absolute Fourier sum}.
\]
The convergence and the uniform decay of the Fourier tails hold for the whole compact family. These assertions also follow by integrating \(\partial_s U_m\) from 0 to \(L_m\). [Exterior domain dependence](https://www.sciencedirect.com/science/article/pii/S0022247X99965368)

## 2. Estimate the conormal far enough into its complex angular strip

Fix \(A>0\), to be chosen by the geometry alone. Take
\[
 T=T_m=\frac{(P-1)\log m+\log\log m+\log A}{m},\qquad L=2T.
\]
Thus \(m^{-P}e^{mT}=A\log(m)/m\). Use Fourier norm \(\|v\|_w=\sum_{n\in\mathbb Z} e^{w|n|}|v_n|\). On the *exterior* strip \(0\le s\le L\) put \(w(s)=T-s/2\). The finite Laurent formula gives \(\|V_m(s)\|_{w(s)}\le C(1+\log m)^2=:M_m\). Indeed the old finite modes are bounded, the new mode of \(tf'_m\) has weighted size at most \(m^{1-P}e^{mT}=A\log m\), and convolution bounds the norm of the squared modulus on the real circle. The identical estimate applies at \(s=-u\) with \(0\le u\le T\), in the narrower angular weight \(T-u\). In particular \(T^2M_m\to0\).

Let \(b_{m,n}\) be the Fourier coefficients of \(B_m\). With zero data at \(0\), the homogeneous \(n\)th solution with upper data \(Lb_{m,n}\) is \(Lb_{m,n}\sinh(|n|s)/\sinh(|n|L)\), with the linear interpretation at zero. Its weighted norm is \(\le C L\|B_m\|_0\), since \(w(s)\le (L-s)/2\). The zero-boundary Dirichlet Green kernel for \(-\partial_s^2+n^2\) satisfies
\[
   G_n(s,v)e^{|n||w(s)-w(v)|}\le C L .
\]
For \(|n|L\le1\) use the interval kernel at zero frequency as a majorant. Otherwise compare with \(e^{-|n||s-v|}/(2|n|)\). Consequently the integral term for the actual equation has operator norm \(\le CL^2M_m\) in \(\sup_s\|U(s)\|_{w(s)}\). This proves \(\sup\|U_m\|_{w(s)}=O(L)\); one can first solve by contraction in this space and identify the solution with the physical one by uniqueness of the small-strip Dirichlet problem (\(\pi^2/L^2>\|V_m\|_\infty\)).

The derivative of the same Green kernel at zero has absolute value \(\sinh(|n|(L-v))/\sinh(|n|L)\), with the linear limit at \(n=0\). Multiplication by \(e^{|n|(T-w(v))}=e^{|n|v/2}\) leaves it uniformly bounded. Hence, with \(q_m=\partial_sU_m(0,\cdot)\),
\[
 \sum_n e^{T|n|}
 \left|(q_m)_n-\frac{|n|L}{\sinh(|n|L)}b_{m,n}\right|
      \ \le\ C L^2 M_m=o(1).
\]
The notation includes factor one at \(n=0\). The multiplier times \(e^{T|n|}\) is bounded uniformly, and tends to one at fixed \(n\). It follows that \((q_m)_n\to(q_g)_n\) for every fixed mode and that the weighted tails satisfy
\[
    \lim_{N\to\infty}\limsup_{m\to\infty}
    \sup_{k,d}\sum_{|n|>N}e^{T|n|}|(q_m)_n|=0 .
\]
Bounding the amplified conormal tails is necessary. Ordinary smooth convergence of wall values alone gives no estimate at an \(m\)-dependent complex displacement.

## 3. An inward path with a second physical boundary contact

Write \(Y(u,\theta)=U_m(-u,\theta)\) for the analytic continuation from the zero wall. Its homogeneous initial term has coefficients \(-\sinh(|n|u)(q_m)_n/|n|\). At weight \(T-u\) its norm is \(\le C u\). The Duhamel kernel over \(0\le v\le u\le T\) has weighted norm at most \(u-v\), by \(\sinh x/x\le e^x\) and the loss of angular weight \(u-v\). Thus the integral equation with coefficient \(V_m(-v)\) is a contraction with norm \(O(M_mT^2)\) in \(\sup_{0<u\le T}\|Y(u)\|_{T-u}/u\). Its correction to the homogeneous initial term, divided by \(u\), is \(O(M_mT^2)\). The constructed solution agrees with the physical field across \(s=0\) by its Cauchy data and elliptic uniqueness. On open subintervals \(u<T\) the series is classical; continuity extends the field to the endpoint. Equivalently join the two weak solutions across the matching Cauchy traces and apply analytic elliptic regularity. The weighted-tail result, followed by convergence on any fixed finite mode set, proves
\[
   \sup_{k,d,\theta,\ 0<u\le T}
       \left|\frac{U_m(-u,\theta)}{-u}-q_g(\theta)\right|\longrightarrow0 .
\]

For every parameter pair \(q_g\) is nonzero somewhere on *each* component, since no nonzero physical plane-wave total field can have zero Dirichlet and Neumann data on an open boundary arc. Continuity and compactness bound its maximum below uniformly over \(I\times S^1\), with uniform angular continuity. Choose a point \(\theta_0\) attaining this bound, with unit outward normal \(\eta\) of the original curve. Take \(\theta\) within \(\pi/m\) of \(\theta_0\) satisfying \(e^{-im\theta}=\eta\). The constructed field is nonzero all along \(0<u\le T\) at this \(\theta\).

The physical path \(z(u)=f_m(e^{-u+i\theta})\) starts on the wall, directed inward by conformality. It returns to the wall at some positive \(u<T\). Here are estimates that do not assume convexity. From \(u=0\) to \(u=T\) the old map moves by at most \(C_g T\), using the fixed Laurent derivative on a collar. The added term moves by \((A\log(m)/m-m^{-P})\eta\). The normals of the new curve at the starting point converge to \(\eta\) uniformly, its tubular radius is bounded below, and its signed distance has uniformly bounded Hessian on a smaller tube by \(C^2\) boundary convergence. The whole path lies within \(O(T)\) of its starting point. Choose \(A>4(P+1)(1+C_g)\) for all components. At the endpoint the signed exterior displacement is then positive, by the signed-distance Taylor estimate with \(O(T^2)\) error. Initially it is negative. Other components stay a fixed distance from this tube.

Suppose a buried rival has the same full column and is disjoint from this component's true wall. Its physical total field is regular near the start and agrees with the true exterior field by Rellich. Composition with \(f_m\) solves the pulled-back equation wherever the path misses the rival, **even at a critical point of the map**, because the planar Laplacian transforms with factor \(|f'_m|^2\). Unique continuation in the open parameter plane identifies it with the field just constructed. It cannot first hit the rival on the positive path, since its trace there would be zero while the constructed field stays nonzero. At the second physical contact the actual rival field is zero by equality on the true exterior and continuity. This contradicts the same nonzero path value. This step uses only the local collar. It does not depend on a guessed global ordering of inverse sheets or on the shape of the buried material.

For closed containment, a same-sided contact at a true wall forces the entire connected true wall to be shared. In the plane a shared outer Jordan wall is the entire filled component, since an admissible obstacle has connected exterior. Thus a proper buried rival must miss the entire wall of some changed component and the preceding contradiction applies. [Contact theorem](cusp.md)

**What worked.** The perturbation decays in every prescribed finite smooth norm, but grows on the inward parameter path enough to send its endpoint across the wall. The zero Dirichlet trace and the strip Green kernel keep the continued conormal under control for exactly that distance. **What failed.** A real-axis estimate on the perturbation or on the scattering data cannot control the inward field by itself. The algebraic ripple amplitude used here loses control in a fixed positive-width analytic norm. An exponentially small ripple and a radially integrated coefficient estimate give a separate positive-width construction for analytic reference walls. [Fixed-strip criterion](native-laurent-return-certificate.md)

## 4. Exclude protrusions and recover the approximation theorem

Use a smooth reference arbitrarily close to the requested original in the chosen smooth neighborhood, with connected nonzero exterior for every physical wave of the band. Such references are provided by the [deterministic exterior-path theorem](all-waves-soft.md). This exterior condition persists for all shapes in one sufficiently small \(C^2\) neighborhood on the compact band. Indeed, a contrary sequence of shapes and compact wave parameters has a limiting wave at the reference. An enclosing circle gives uniform far nonvanishing. Almost every point outside the reference is connected to infinity by a compact nonzero path that persists locally uniformly. The interior and wall of the reference respectively give eventual exclusion from the exterior and a null set. Consequently the exterior area inaccessible by nonzero paths tends to zero. Every bounded nonzero component at the varying shape has Dirichlet zero boundary values and supports a nontrivial \(H^1_0\) quadrature at \(k^2\), by level truncation, so costs at least one fixed positive Faber–Krahn area. This proves the required uniform openness. If the nonzero exterior is connected, any same-data rival lies in the true solid by first-contact continuation on nonzero paths from infinity. [Exterior argument](connected-field.md)

Approximate each component of this reference by a finite Laurent exterior chart \(g\) in the required smooth norms. The normalized exterior Riemann map of a smooth Jordan domain extends smoothly and regularly to its boundary by the smooth boundary mapping theorem, using inversion to reduce exterior to interior. Truncating its smooth boundary Fourier series preserves arbitrarily many prescribed derivatives; its exterior Laurent form has exactly the allowed positive and negative powers. Boundary embeddings and positive separations persist. Choose these base charts inside the open exterior condition and then apply Sections 1–3 without leaving that neighborhood. For \(0<k<a\) one may use the existing uniform small-body theorem with a single enclosing ball for the constructed shapes, taking \(a>0\) sufficiently small. This completes the assertion including a band with lower endpoint zero. [Smooth boundary mapping theorem](https://citeseerx.ist.psu.edu/document?doi=bea4dddae9c5cde1c83cd0de46dd29fb7a56cd62&repid=rep1&type=pdf) · [Uniform small-frequency estimate](planar-nicholson-radius.md)

**What worked.** The inner argument is deterministic and simultaneous on the band even for an arbitrary analytic base configuration. Exterior accessibility is used only to rule out protruding rivals. Multiple connected components can be treated in disjoint local collars using the one physical total field of the full array. **Limit.** The density statement makes an arbitrarily small physical change to the chosen reference and gives no assertion that the original unmodified reference itself is identified. The order needed for the construction is presently existential.

[Two numerical experiments, including the unmodified oval](soft-cubic-return-experiments.md) · [Independent arbitrary-mark and component extension](soft-high-laurent-return-audit.md)
