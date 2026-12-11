# Finite exceptional directions with a bound only on the number of buried components

Fix a bounded nonempty planar sound-soft solid \(D\) with one-sided \(C^2\) boundary and connected exterior, and \(k>0\). Let \(D_0\) be one of its closed Jordan components. For every finite \(M\), **only finitely many incident directions** admit a contained matching rival \(K\) changing \(D_0\) with
\[
                         \#\pi_0(K\cap D_0)\le M.
\]
There is no bound on the energy of the competing solutions. No common boundary chart, lower thickness or restriction on sealed pockets in a limit is imposed. By [exterior finiteness](../scratchpad/soft-angular-exceptional-rivals.md) and the finitely many choices of \(D_0\), the same finiteness conclusion holds for **all rivals with at most \(M\) components**, including protruding ones. Along any sequence of distinct exceptional directions with a fixed pattern of changed components the count must tend to infinity on each changed component.

The proof builds on the [rough limit chart argument](rough-angular-limit-chart.md). The new points are a way to exclude escape to infinity without any limiting wave, and a planar subdivision that supplies a bounded physical wave just where the chart argument needs it. The assertion does not decide a prescribed isolated direction.

## 1. Continue the rim with no limiting solution

Assume distinct matching directions \(d_j\to d_*\). By [the rough limit argument, §1](rough-angular-limit-chart.md) the changed rim is analytic with uniform erosion after deleting finitely many directions. As there, restore other components, and pass to a Hausdorff limit \(L\Subset D_0^\circ\) of the material inside \(D_0\), with at most \(M\) components. The empty case is allowed. Let \(\Omega\) be the open fluid inside that rim accessible from the rim after removing \(L\). We have no global bound on the physical \(K_j\)-fields \(U_j\).

Use \(w=x-iy\) as the free characteristic, \(z=x+iy\) as its independent partner. Take a strip of disjoint simple exterior \(w\)-paths from the rim, eventually radial \(w=s e^{i\theta}\), as in [the exterior path argument, §§2–4 and 6](countable-planar-angular-exceptions.md). Its final sector may be chosen arbitrarily close to the direction of maximal exponential growth of the incident \(w\)-factor at \(d_*\). Write \(z=Z(w)\) for the analytic rim graph continued with \(Z'\ne0\) and \(Z(w)\in\Omega\) after the start. Use \(T(e)\) for the universal real endpoint value at incidence \(e\) given by (1)–(2) there. It is defined by the graph independently of any limiting solution. Every compact reached segment misses the material of all sufficiently late \(K_j\), so \(T(d_j)\) agrees with the actual physical value there. Consequently the distinguishing pole argument still gives injectivity of \(Z\) on the entire open reached strip, excludes finite return to the rim, and gives \(T_b(e_0)\ne0\) for some incidence at each convergent finite terminal pair \((z_b,w_b)\).

Use as critical and singular value exclusions the **countable union** from the individual \(K_j\)-fields. Each of their scalar analytic zero curves on its product cover has the normalization and countability properties of the exterior path argument. At any hypothetical finite stop in \(\Omega\) with a convergent path, the whole compact path avoids every sufficiently late \(K_j\). Any one of those fields supplies the regular continuation after the exclusions. Its initial graph is the same by the analytic rim, and normalization gives extension in a local product chart.

In particular \(\int_{\rm reached}|Z'|^2\le |D_0|\). For almost every label the physical path has finite length to any finite stop. We show next that a positive-measure set of labels has such a stop.

## 2. A large-ray estimate for the universal angular value

Suppose instead that almost every label reaches infinity. Write the incident plane for \(d_*\) as
\[
      \exp(a z+b w),\qquad
      a=ik\bar\delta/2,\quad b=ik\delta/2,\quad
      \delta=d_{*,1}+i d_{*,2},\quad ab=-p=-k^2/4.
\]
On a final ray put \(\lambda=b e^{i\theta}\), \(c=\Re\lambda>0\), \(X(s)=Z(se^{i\theta})\), and \(g(s)=s|X'(s)|\). Almost every such ray satisfies
\[
                      \int^\infty g(s)^2\,\frac{ds}{s}<\infty .        \tag{1}
\]
All estimates up to (6) can be made for any fixed finite choice of these rays. Let the initial points be \(z_0,\ w_0=\bar z_0\) on each path. Use the kernel \(R(u,v)=\sum_{n\ge0}(-puv)^n/(n!)^2\) and the anchored native edge \(A(w)=V_{d_*}(z_0,w)\). The exterior Volterra equation is
\[
                    A(w)=\int_{w_0}^w \mu(t)R(z_0-Z(t),w-t)\,dt.
\]
For any fixed trial \(x\) in a bounded set define
\[
 B(x,w)=A(w)+\int_{w_0}^w R_v(x-z_0,w-t)A(t)\,dt .
\]
The convolution rule \(B(x,w)=\int_{w_0}^w \mu(t)R(x-Z(t),w-t)\,dt\) follows by multiplying the absolutely convergent primitive series, or expanding and integrating the monomials on the intervening path. In the latter argument primitives use only endpoints. Differentiate at fixed \(x\), then set \(x=Z(w)\). This gives the useful form
\[
 \mu(w)=B_w(Z(w),w)
          -\int_{w_0}^w R_v(Z(w)-Z(t),w-t)\mu(t)\,dt.                 \tag{2}
\]
On the final ray, uniformly for bounded \(x\),
\[
                       B_w(x,w)=b e^{ax+bw}+O(e^{C\sqrt s}).
\]
Indeed the scattered native edge and its derivative have this error bound by the [native layer estimate](countable-planar-angular-exceptions.md), and the primitive kernels preserve it. For the incident part the full two-axis formula adds only a bounded initial value times a Bessel kernel and a finite first-axis history to obtain the exact incident exponential. The omitted terms and their derivatives have the same error bound.

For \(w=s e^{i\theta}\), \(t=v e^{i\theta}\), the integral kernel in (2) is bounded by
\[
                C|X(s)-X(v)|\,e^{C\sqrt{s-v}},\qquad v\le s .
\]
Its \(L^1(dv)\) norm after multiplication by \(e^{-c(s-v)}\) tends to zero as \(s\to\infty\). Indeed (1) gives \(X(s)-X(s-h)\to0\) uniformly for \(0\le h\le H\) at each fixed \(H\), and the tail is exponentially integrable. Contributions of the initial compact path are \(O(e^{C\sqrt s})\). Taking the supremum in the weighted norm \(e^{-cs}|\mu|\), first on bounded segments and then to infinity, proves boundedness by absorption, and substitution proves
\[
               \mu(s e^{i\theta})=b e^{a X(s)+\lambda s}+o(e^{cs}).
                                                                    \tag{3}
\]
For the conjugated leg in the exterior endpoint formula the corresponding exponent on the ray \(\bar w=s e^{-i\theta}\) has real part \(-c\). Applying the same proof with positive weight \(c/2\) gives \(|\nu(\bar w)|=O(e^{cs/2})\).

Let \(r\to\infty\) through radii for which, with \(\epsilon\to0\),
\[
              \int_{r-L}^r g(v)^2\,dv\le \epsilon^2 L
                       \qquad(1\le L\le r/2).                        \tag{4}
\]
We claim the entire path up to this radius has the approximation
\[
 \sup_{s_0\le s\le r} e^{-cr}
      \left|T_s(d_*)+e^{aX(r)+\lambda s}\right|\longrightarrow0,      \tag{5}
\]
where \(s_0\) starts the radial end. The incoming compact piece is bounded as well.

In the first leg of the endpoint formula the kernel multiplying \(-\mu(t)\) is \(R(X(s)-Z(t),\overline{X(s)}-t)\). The part with \(v\le r/2\), including the initial history, costs \(O((1+r)e^{cr/2+C\sqrt r})\). The entire conjugated leg has that bound too. For \(r/2\le v\le s\le r\), Cauchy-Schwarz and (4) give
\[
             |X(s)-X(v)|\le C\epsilon(1+r-v)/r .
\]
Hence the kernel is bounded by \(e^{C\sqrt{\epsilon(1+r-v)}}\), tending uniformly to 1 on each bounded terminal length. After division by \(e^{cr}\) we may replace it by 1 with error \(o(1)\), by the integrable majorant \(Ce^{-c(r-v)+C\sqrt{1+r-v}}\), uniformly in \(s\). Likewise use (3) and replace \(X(v)\) by \(X(r)\). Integration of \(b e^{a X(r)+\lambda v}e^{i\theta}\,dv\) gives (5).

## 3. Alternating high values cannot be supplied by finitely many large regions

We recall a uniform elementary area fact. In a bounded planar region contained in a fixed disk, any component of \(\{u>H/2\}\) reaching \(u\ge H>0\) for a real Helmholtz solution with zero Dirichlet boundary has area at least \(\eta>0\), depending only on the disk and \(k\). Indeed let \(P=\max u\) there. The difference \(u-H/2\) is bounded above by the zero-boundary disk Green potential of \(k^2 P\) times the indicator of the component, by the ordinary maximum principle. The integral of the disk kernel over any set of area \(m\) is at most \(C m(1+|\log m|)\) for small \(m\), uniformly in the target, by the integrable logarithm. Since \(P-H/2\ge P/2\), the claim follows. The same holds for \(-u\). Write \(N_0\) for an integer bounding the number of these high components, of either sign, in the shell of any \(K_j\).

Choose \(2N\) labels in strip order with \(N>N_0^2\), satisfying (1) and with the numbers \(\omega_i=\Im\lambda_i/c_i\) rationally independent. This is possible by full measure and strict monotonicity of the tangent on a small sector. We will prescribe alternating signs for the real part of (5). Choose constants \(0<m\le |e^{a X}|\le M_1\) on all of \(D_0\), then \(A_0\) so large that \(M_1 e^{-A_0}<m/16\). The sector at the outset may be chosen so narrow around maximal growth that \(|\omega_i| A_0<\pi/8\).

There are arbitrarily large simultaneous logarithmic sizes \(P\), with \(r_i=P/c_i\), satisfying (4) on all rays and
\[
 \arg\big(-e^{aX_i(r_i)+\lambda_i r_i}\big)
     \text{ within }\pi/8\text{ of }0\text{ or }\pi
                  \text{ according to the prescribed sign}.         \tag{6}
\]
Indeed vary \(P\in[T,2T]\) as \(T\to\infty\). Each \(X_i(P/c_i)\) varies by \(o(1)\) over the entire block by (1) and Cauchy-Schwarz. With these shifts frozen, the linear flow \(P\mapsto(\omega_i P)_i\) visits the prescribed product of smaller arcs for a fixed positive fraction of the block, uniformly in the shifts. This follows by integrating a continuous nonnegative bump on the product of arcs, using uniform trigonometric approximation and rational independence. For (4), the integral of \(g_i^2\) on \([T/(2c_i),2T/c_i]\) is \(o(T)\) by (1). The weak \(L^1\) maximal inequality applied to this truncation excludes only \(o(T)\) parameters for all finitely many rays together, with \(\epsilon\downarrow0\) sufficiently slowly. This proves simultaneous selection.

Fix a large such \(P\), put \(H=m e^P/2\), and use (5). At each positive endpoint \(\Re T(d_*)>H\), and on its entire incoming path \(\Re T(d_*)>-H/2\). In fact within \(c_i(r_i-s)\le A_0\) the leading term stays within \(\pi/4\) of the prescribed sign, and farther back its modulus is \(<m e^P/16\). The negative paths have the reversed inequalities. On this **fixed finite family of compact paths** the same strict conclusions hold for \(\Re U_j\) for all large \(j\), by angular continuity and access.

Label each endpoint by its high component of the relevant sign at level \(H/2\). Two consecutive positive-negative pairs must have the same ordered component labels, meaning two distinct pairs in the list \((1,2),(3,4),\ldots,(2N-1,2N)\). Join the two positive endpoints inside their common high component and do likewise for the two negative endpoints. Together with the incoming paths these give disjoint connections between alternating points of the Jordan rim. The incoming paths are disjoint by injectivity, each avoids the opposite high component, and the two connecting regions are disjoint. This contradicts planar separation in the closed Jordan disk. Thus a positive-measure set of finite stops exists.

## 4. Many actual crosscuts

A finite stop for almost every remaining label has \(z_b\in L\), by §1. For each fixed point \(a_0\), the labels terminating at \(a_0\) have measure zero. Indeed insert in the area formula the square of a weight equal near \(a_0\) to
\[
               \frac1{|z-a_0|\log(1/|z-a_0|)}
\]
and zero outside a small disk. It is square integrable in the plane, while every path ending at \(a_0\) has infinite weighted length. Fubini and Cauchy-Schwarz on bounded strips give the assertion. Thus we may avoid singleton material components and choose arbitrarily many pairwise distinct physical endpoints.

For each accessible nondegenerate component of \(L\), fill its bounded holes and let \(\xi\) be the inverse Riemann coordinate of its spherical exterior into the unit disk, as in [the rough chart, §4](rough-angular-limit-chart.md). The injective composition \(\xi\circ Z\) also has finite Dirichlet integral on the reached strip, at most \(\pi\). Since there are only finitely many components, we may additionally require finite length of the incoming path in each relevant disk coordinate.

For each selected label, **all sufficiently late \(K_j\) hit its physical track strictly before the terminal point**. Here is the argument. If infinitely many miss the open track but touch the endpoint, \(T_b(d_j)=0\) for those directions, impossible by the pole test and angular analyticity. If some \(K_j\) misses the entire closed track, its own two characteristic fields provide analytic germs on a full terminal product, with the arriving graph in their joint zero set. Neither characteristic fiber can vanish identically for a scalar phase by its incident growth on the full free cover. As in [the finite normalization argument, §5](countable-planar-angular-exceptions.md), the arriving graph has a local parameter
\[
                      z=z_b+\lambda^n,\qquad w=W(\lambda)
\]
with \(W\) holomorphic, and the whole angular family extends analytically in the real parameter disk with the finite angular order bound. Some incidence is nonzero at the center. The angular trace theorem allows only finitely many angles with zero arcs in a sufficiently small disk, including arcs arbitrarily near the branch point. But an interior point on the arriving track inside its projected disk is accessible for all late rivals. Each has material close to \(z_b\) by Hausdorff convergence. Join to a material interior point by a segment in the disk missing \(z_b\), and lift up to first contact. A small free-side wall chart away from the center yields a zero arc on the lift. This contradiction proves the hit assertion.

The first hits tend to the terminal points by compact avoidance of every earlier segment. The incoming curves truncated at these hits are pairwise disjoint simple arcs from the rim to the respective walls. For each finite choice of labels, pass to a subsequence with fixed partition according to which component of \(K_j\cap D_0\) was hit. Taking sufficiently many labels, retain \(2n+1\) in order hitting the **same component** for every \(j\) of this subsequence, with \(n\) arbitrarily large. They end on a single Jordan wall, since admissible rivals have connected exterior. We can also suppose this component converges to a continuum in \(L\), so the limiting endpoints are on the same nondegenerate component of \(L\).

## 5. A small chamber and one bounded physical limit

Temporarily fill the other material components with fluid. In the Jordan annulus between the rim and the common hit wall our disjoint crosscuts divide the annulus into sectors in their rim order. This follows by cutting open along one crosscut and applying Jordan separation successively. Use the \(n\) disjoint chambers between tracks \(2i-1\) and \(2i+1\), each containing the intervening track \(2i\). Restore the other material by deletion. The chambers still have disjoint interiors and total area at most \(|D_0|\). Their only non-Dirichlet sides are portions of the indicated fixed tracks. On these sides the physical values are uniformly bounded by the continuous angular formulas up to the finite endpoints. This bound may depend on the chosen tracks.

Choose \(n\) so large that \(|D_0|/n\) is below a small-area threshold, and on a subsequence take one fixed pair of sides with chamber area at most this number. On its fluid the physical fields are uniformly bounded. Indeed if \(P_j\) is the supremum of one absolute real phase, the disk Green comparison of §3 applied to either sign gives
\[
            P_j\le \sup_{\rm sides}|U_j|
                      +C k^2 P_j\,m_j(1+|\log m_j|),
\]
where \(m_j\) is the chamber area. Choose the threshold so the multiplier is below \(1/2\). No geometry of this chamber beyond the crosscut subdivision is used.

Let \(\gamma\) be the middle track, \(z_b\) its terminal point, and \(\Gamma\) the two full closed side tracks. On the component of \(\Omega\setminus\Gamma\) containing the open middle track, compact subsets lie in the chosen chamber for all sufficiently late indices. Indeed connect to the middle track by compact paths, which miss the two sides and avoid late material. Interior estimates and compactness give a bounded limiting physical wave \(V\) there. It agrees with the continued native field at \(d_*\) in the free rim collar between the two sides, hence glues through that arc to the physical exterior. Both phases are independent on the resulting connected open set. This set, together with a small rim crossing, suffices for all product continuations below.

For any smooth cutoff \(\chi\) supported in \(D_0^\circ\setminus\Gamma\), the field \(\chi U_j\) restricted to the chosen chamber and extended by zero elsewhere belongs to \(H^1_0(D_0^\circ\setminus K_j)\) and has bounded \(H^1\) norm. Vanishing near the artificial sides and the genuine zero walls justify the extension. Test with \(\chi^2 U_j\) in the chamber and use the uniform bound just proved. The [planar Mosco theorem](near-disk-rival-limits.md) places every weak limit in \(H^1_0(D_0^\circ\setminus L)\), and on the indicated open component it equals \(\chi V\). We can take countably many such cutoffs equal to one on a covering by smaller balls of \(D_0^\circ\setminus\Gamma\).

## 6. Verification of the rough chart assumptions

Use the filled limiting continuum \(C\) of §4 and its exterior disk parameter. The inverse image of the middle track tends to one parameter on the circle, as in [the rough chart, §4](rough-angular-limit-chart.md), with finite parameter length by our label choice. The two side tracks have distinct limiting parameters from the middle one. Indeed each tail has a single limit parameter, at which its physical endpoint is the nontangential limit of the Riemann map by the Lindelöf principle. Different physical endpoints therefore give different parameters. Compact initial pieces avoid the circle. Hence a small conformal half-disk at the middle parameter avoids both side tracks. Its open image is in the indicated component of \(\Omega\setminus\Gamma\), by connectedness and the clearance of the finitely many other components outside \(C\). This assertion needs no small-diameter bound on the full prime-end impression.

Write \(z=z(\tau)\) for the flattened conformal map and \(u=V(z,\bar z)\). This function is bounded and has zero radial trace almost everywhere on the edge. In fact almost every parameter has a finite nontangential physical limit on \(\partial C\subset L\), different from the two side endpoints by boundary uniqueness. The other parts of the side tracks are disjoint from \(L\). At each such limit one of the preceding cutoffs is identically one in a neighborhood. The pullback of its weak limit is \(H^1\) with zero trace on the diameter, by conformal invariance and compact approximation as in the rough chart proof. Its vertical limits are zero almost everywhere by absolute continuity on lines. The countable cover gives the assertion for \(u\). Equivalently the bounded solution minus its local Dirichlet Green potential is bounded harmonic with zero trace there, since the potential tends to zero at the edge by [the small-area estimate](rough-characteristic-edge.md). This also gives the nontangential version of the trace.

The bounded case of [the rough edge lemma, §2](rough-characteristic-edge.md) now gives \(u=O(|\Im\tau|)\) and bounded continuous \(Q=\partial_\tau u\) up to the diameter. Along the middle track the integrated physical gradient is finite. Indeed in the conformal chart it costs at most a constant times \(\sup|Q|\) times the already finite parameter length. Earlier compact portions are regular. This replaces the global energy estimate (3) in [the rough limit chart](rough-angular-limit-chart.md).

All subsequent steps of that proof, §§4–7, now apply on this connected open physical set. In detail, the moving histories start on the middle rim arc, and their free edges are the true exterior ones. The physical track is simple rectifiable with finite integrated gradient and a chosen limiting incidence \(d_*\). Its complex graph is a joint zero for \(V\), by analytic continuation of the true rim identity on the product covers. The physical conformal half-disk lies entirely in the bounded-wave component and has the zero trace just verified. The frozen histories yield the continuous joint graph, and the rough characteristic lemma gives a regular analytic crossing on the carried branch with a nonzero angular value preserved by the history transport. Finally all compact interior accesses miss late material and the analytic crossing lies on \(L\). The local first-hit argument there forces infinitely many distinct angular zero arcs, contrary to the angular trace theorem.

This concludes the proof. The bound on component count enters in the limiting conformal chart and the planar zero-trace convergence, and decisively in obtaining many tracks terminating on one wall. A collection of tracks terminating on distinct tiny components need not cut off any chamber.
