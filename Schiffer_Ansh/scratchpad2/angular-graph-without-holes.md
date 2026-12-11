# The continued angular graph has a single-valued inverse and no local holes

This note treats a possible sequence of **distinct** exceptional incident directions for a fixed planar obstacle at fixed $k$. It removes a component-count restriction from one local step of the [bounded-count argument](bounded-count-angular-finiteness.md). It does not remove that restriction from the finiteness theorem.

Use §§1 and 4 of that argument up to, but excluding, the selection of many tracks on one component. The initial data used below are the following.

* A changed analytic Jordan rim, late strictly buried material $K_j$ in it, directions $d_j\to d_*$ pairwise distinct, and a Hausdorff limit $L$ of the buried material. The material is uniformly separated from the rim. Restore all other true components as in that proof.
* A simple exterior characteristic slit in $w$, starting transversely at $w_0=\bar z_0$ on the conjugate rim and reaching a finite free endpoint $w_b$. The continued rim identity has $z=Z(w)$, $Z'\ne0$ before the endpoint. The physical path after the start lies in the open rim interior off $L$ and converges to $z_b\in L$. Every compact preterminal access avoids the material for all sufficiently large $j$.

Choose a closed free $w$-disk $B$ around $w_b$ so the slit first enters at $b$ and then stays in it, with transverse entry. Use a smooth slit as in [the angular path proof](countable-planar-angular-exceptions.md), so this is possible near its regular free endpoint. Let $a=Z(b)$. Take a small physical disk $A$ compactly in the rim and containing this last segment with its end. Require $k^2<\lambda_1(A)$, possible by shrinking the disks. Start $W(z)=Z^{-1}(z)$ at $a$. Continue by arbitrary piecewise smooth paths in $A\setminus L$ subject to $W\in B^\circ$ after entry. Allow zeros of $W'$, and take all holomorphic continuations in $z$ under these conditions.

**Conclusion.** The continuation is single valued in the physical coordinate $z$. The open reached region $\Omega\subset A\setminus L$ is simply connected. There is no hypothesis on the number of components of $L$ or of the individual $K_j$.

## 1. Access-independent real data

Write $p=k^2/4$ and $R(u,v)=\sum_{l\ge0}(-puv)^l/(l!)^2$. For each incidence the native total has real evaluation $T$ along a continued graph given by [the two history integrals, §2](countable-planar-angular-exceptions.md). For the first history let $U$ denote the complexified total and $F=U_w$. At fixed trial $V\in B$ the graph identity gives
\[
 U(z,V)=J_{W(z)}F(z,\cdot)(V),\qquad
 \partial_zF=-pJ_{W(z)}F,\qquad
                   J_c f(V)=\int_c^V f(t)\,dt .                       \tag{1}
\]
These identities involve no inverse derivative. They give invertible linear transport in the disk algebra $\mathcal A(B)$, the holomorphic functions in $B^\circ$ continuous on $B$ with uniform norm, by ordinary linear evolution along each compact path. The second history uses the conjugate path and the other native edge. More precisely, for the first native edge $A_1(t)=U(z_0,t)$ put
\[
 \begin{split}
 C(z,V)&=A_1(V)+\int_{w_0}^V R_v(z-z_0,V-t)A_1(t)\,dt,\\
 I(z,Y)&=\int_{w_0}^{W(z)}\mu(t)R(z-Z(t),Y-t)\,dt .
 \end{split}                                                        \tag{2}
\]
In $C$ use the fixed incoming slit to $b$ followed by a path in $B$. In $I$ the initial density $\mu$ solves the first Volterra equation of that angular proof. After $b$ use $t=W(x)$, $Z(t)=x$, $\mu(t)\,dt=F(x,W(x))W'(x)\,dx$ along the chosen physical path. The first integral in $I$ before $b$ is retained with the current trial values $z,Y$. Then
\[
                    U(z,V)=C(z,V)-I(z,V),\qquad V\in B.
\]
This follows by the primitive convolution identity in [§2 of the bounded-count proof](bounded-count-angular-finiteness.md), first on the original graph and then by continuation using (1). Equivalently differentiate (2) in $V$ and use the mixed equation. These formulas continue at zeros of $W'$ by holomorphy. For each fixed history $I$ is entire in $Y$. The real evaluation is the negative sum of $I(z,\bar z)$ and its opposite-edge counterpart.

If two paths reach the same $z$, the two real evaluations agree **as germs for all incidences**. On the pair of compact paths and a common small endpoint neighborhood, all sufficiently late matching obstacles are absent. For each such $j$ both real evaluations at $d_j$ therefore coincide with the same physical solution by continuation from the rim. Angular analyticity gives the claim pointwise throughout the neighborhood. This identity is linear in native total fields. It is preserved in limits of uniform first jets on the real conjugate of the slit up to $b$ and the disk $B$. Indeed the exterior characteristic edge formulas in [the rough chart proof, §2](rough-angular-limit-chart.md) integrate values and first jets along those real paths. The Volterra map on the slit and the subsequent transport (1) are bounded on fixed compact histories. In using (1), derivatives of the edges can equivalently be obtained by differentiating their path formulas, which uses only the endpoint first jet and integrals of first jets.

## 2. Independent initial edges

The required approximation statement is for a compact real set $J$ consisting of the conjugated incoming slit and disk. Its complement in the native exterior $E$ is connected. Smooth compatible complex first jets on $J$, zero near the starting point and agreeing near the disk with a local Helmholtz solution, can be approximated uniformly by finite complex linear combinations of native total fields.

For the proof represent any annihilating continuous functional on first jets by measures acting on values and first derivatives, giving a distribution $T_0$ supported on $J$. Apply it in the source argument of the outgoing Dirichlet Green kernel. The resulting distribution in $E$ has zero far field by mixed reciprocity, including the source derivatives on the analytic starting patch. It vanishes on $E\setminus J$ by Rellich and connectedness, and its Helmholtz image in $E$ equals $\pm T_0$ there in the distributional sense on $E$. On any smooth open interior piece of slit outside the disk a distribution supported on the slit is locally a finite sum of normal derivatives of tangential distributions. A highest nonzero normal order would increase by two under the elliptic operator, whereas $T_0$ has normal order at most one. Thus the Green distribution and $T_0$ vanish on those pieces. The Green distribution inside $E$ is now supported on the disk. Pairing its Helmholtz image with a smooth extension of the desired jets supported away from the starting rim gives zero, since that extension is a Helmholtz solution near the disk. Such an extension follows from tubular coordinates on the smooth arc and compatibility at entry. Hahn–Banach proves the approximation.

We can therefore test the real evaluation identity with the opposite edge identically zero and a freely prescribed smooth $A_1$ on the incoming slit, zero near the start and agreeing near entry with a holomorphic germ on a neighborhood of $B$. To see compatibility, along the real conjugate slit evaluate the expression $C$ of (2) using the initial subslit up to the current endpoint, together with its formal first derivatives using the tangential derivative $dA_1/dw$. The chain rule gives compatible first jets, and near the disk the expression is a genuine local Helmholtz solution. The corresponding axis traces are exactly $A_1$ and zero. For instance approximate the tangential derivative uniformly on the slit and disk by polynomials by polynomial approximation on a compact set with connected complement, then integrate from $w_0$. For each polynomial primitive the two-axis formula is entire and recovers those traces since its value at $w_0$ is zero. Uniform convergence of the primitives and derivatives on the slit and disk proves the trace assertion. This polynomial argument checks the traces only. The first-jet approximation by native solutions was proved separately above.

For these data the second history vanishes, so the equality of real germs says $I_1(z,\bar z)=I_2(z,\bar z)$. By complexification and entireness in $Y$, $I_1(z,Y)=I_2(z,Y)$ for all $Y$. Consequently both $U$ and $F$ on $B$ coincide on the two accesses for every such first-edge datum.

## 3. Recovering the physical graph

Take $A_1(b)=0$ and any polynomial derivative $A_1'$ on $B$. Taper its primitive to zero over an incoming slit length $\epsilon$ just before $b$, with uniformly bounded first derivative. The density $\mu$ is zero before that short interval and uniformly bounded on it by the differentiated Volterra equation. Hence uniformly on $B$,
\[
      F(a,V)=A_1'(V)+\int_b^V R_v(a-z_0,V-t)A_1'(t)\,dt+O(\epsilon).
\]
Indeed integrate by parts in $C$ before differentiating in $V$. The initial contributions to $C_V$ and $I_V$ are $O(\epsilon)$. The displayed Volterra operator on $A_1'$ is invertible on $\mathcal A(B)$ by the factorial bound for ordered integration on a chord. Polynomials are dense there, so the attainable states $F(a,\cdot)$ are dense. Transport along either path is invertible.

If $W_1,W_2$ are the two terminal free coordinates, the common $U$ has both as zeros. Choose a transported state $F$ within $1/2$ of the constant one on $B$. Integration of $F$ along the chord from $W_1$ to $W_2$ cannot give zero unless the endpoints agree. The same proof at nearby points gives equality of the germs. Moreover the transport operator $P(z)$ from the entrance state to $z$ is independent of the path since it agrees on a dense set of data. It is holomorphic in operator norm and invertible on the reached region, with
\[
                       P_z=-p J_{W(z)} P .
\]

## 4. Filling loops

Let $\Gamma$ be a smooth Jordan loop in the reached region. For every $f\in\mathcal A(B)$ and every interior $V$,
\[
               \partial_V(P_z f)(z,V)=-p(P f)(z,V).
\]
Integrating by parts around $\Gamma$ gives inductively
$\int_\Gamma z^l (P f)(z,V)\,dz=0$ for all integers $l\ge0$. Indeed for $l=0$ the $z$ derivative integrates to zero, and at order $l$ the result is $l/p$ times the $V$ derivative of the preceding moment. Evaluations separate functions, so all operator moments vanish. The exterior Cauchy integral is zero by expansion at infinity and analytic continuation. The operator-valued Cauchy integral inside $\Gamma$ therefore extends $P$ from its collar.

The operator $J_c$ is compact on the disk algebra, since it sends the unit ball into a bounded uniformly Lipschitz family. Thus $P-I$ is compact by integrating its evolution, and this persists throughout the Jordan interior by the Cauchy formula. The analytic Fredholm theorem gives a meromorphic $P^{-1}$ with finite pole orders there, since $P$ is invertible in the collar. Consequently $J_W=-P_zP^{-1}/p$ extends meromorphically. Apply it to $1,V,V^2,\ldots$ and evaluate at a fixed point of $B$. This extends $W$ and every positive integer power of $W$ meromorphically with a common local upper bound on pole order. A pole of $W$ is impossible. The maximum principle keeps $W$ in the open disk throughout the interior.

For each native incidence continue the angular real field across the Jordan interior. In fact (1) now has a holomorphic solution throughout it from any entrance on the collar by linear evolution on a simply connected region. In (2) retain the preceding history and integrate
\[
              F(x,W(x)) W'(x) R(z-x,Y-W(x))\,dx
\]
from the chosen collar point, with $z,Y$ as trials. The second history extends by the conjugate construction for the opposite edge. The real evaluation solves Helmholtz by identity from the collar. For all sufficiently large $j$ the collar is free of $K_j$, and this solution at $d_j$ coincides there with the actual physical field by compact avoidance and continuation along a fixed access. Every fluid point inside $\Gamma$ connects to that collar inside the Jordan region, by following a path to infinity up to first exit, using connectedness of the physical exterior. Thus the extension agrees everywhere in that fluid.

Any enclosed material component of $K_j$ has zero boundary trace for the extended field. It lies in $A$ and so has first Dirichlet eigenvalue greater than $k^2$. The extension would vanish throughout the component, then throughout the collar and the physical exterior, which is impossible. There is therefore no late material inside the loop. Hausdorff convergence excludes $L$ there as well. Since $W$ is holomorphic and stays inside $B^\circ$, maximality fills the loop. Filling every smooth Jordan loop in a planar domain proves simple connectivity.

**Remaining step.** A Riemann map into this region has finite Dirichlet integral. Its boundary may also reach the auxiliary circles $\partial A$ and $\partial B$. Simple connectivity alone does not provide an open interval of genuine material trace to which the [rough edge argument](rough-characteristic-edge.md) applies.
