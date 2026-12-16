# Arbitrary surrounding material at an annulus of multiplicity four

Work in the plane with closed sound-soft solids having $C^2$ boundaries and connected exteriors. The solids need not be connected. Scale lengths by the prescribed wavenumber so that $k=1$.

**Theorem 1.** There are radii
$$
          a=169.781302819261798\ldots,\qquad
          b=189.666243660205718\ldots
$$
and $\delta>0$ with the following properties.

* The real Dirichlet eigenspace at one in $a<|X|<b$ has dimension **four**, consisting of the sine and cosine modes of orders 170 and 179.
* Take **any** admissible configurations $K\cup A,W\cup A$ with
$$
 \overline B_{a-\delta}\subset K\subset\overline B_{a+\delta},\qquad
 \overline B_{b-\delta}\subset W\subset\overline B_{b+\delta},\qquad
                   A\subset\{b-\delta\le |X|\le b+\delta\}.        \tag{1}
$$
Assume the central solids are admissible and $A$ is disjoint from $W$. Then **every single incident plane wave** distinguishes these configurations by its full complex far field. In particular no two prescribed waves can match there.

The number, shapes, sizes and disposition of the pieces of $A$ are unrestricted within (1). No aperture, capacity, section, transmission or uniform boundary regularity condition is needed. The neighborhood size $\delta$ is qualitative. The [certificate](check_signs_at_annular_crossing.py) concerns the exact limiting radii and the exterior zero count. The compactness argument gives the neighborhood.

The usual dimension test for two waves permits multiplicity four. Here we obtain a contradiction even for one wave. Its inner normal derivative after normalization must change sign at least 340 times, whereas a specified real part of the exterior disk derivative has only 316 zeros. The main point is that this comparison survives arbitrarily small signals and a wall that can fold inside the thin layer.

## 1. A sign comparison across a moving zero wall

We use the setting of (1) of the [normal derivative comparison](when-the-layer-collapses-onto-the-wall.md), called the wall argument. In this section $W$ is any fixed $C^2$ Jordan solid, $t$ denotes signed distance to $\partial W$ positive outwards, and $W_n,A_n$ lie as specified there with $\epsilon_n\to0$. In particular $W_n$ contains $\{t\le-\epsilon_n\}$, is contained in $\{t\le\epsilon_n\}$, and $A_n$ is confined to $|t|\le\epsilon_n$ disjoint from $W_n$. The $K_n$ stay a fixed distance inside. Assume a match for the prescribed wave or pair for every $n$.

Take a fixed nonzero real combination $v_n$ of the total fields' real and imaginary parts for $K_n\cup A_n$. Let $u$ be the corresponding combination for $W$ alone. Use the disk $B$ in the inner collar from the wall argument, but now normalize this **one real function** by $H_n=\sup_B |v_n|$. We have $H_n>0$ for large $n$ since the outer limit $u$ is nonzero. By Section 1 of that argument, the real sequential doubling estimate applies. After extraction $v_n/H_n$ tends smoothly on compact subsets of the open inner collar to a nonzero solution $V$ with zero trace and continuous first derivatives up to $\partial W$. In particular
$$
       |v_n|/H_n\le C(\epsilon_n-t)\quad\text{inside }W_n
             \text{ in the collar},\qquad
       \frac{\partial_{\nu_n}v_n}{H_n}\,dS_{\partial W_n}
                    \longrightarrow q\,dS_{\partial W},             \tag{2}
$$
where $q=\partial_\nu V$, $\nu_n$ points out of $W_n$, and the last convergence is in distributions. These are (7) and (9) of the wall argument, whose proofs work with the individual normalization. They require no lower bound on $H_n$. The physical field $v_n$ vanishes on $\partial W_n$ and solves Helmholtz on both sides of it locally.

**Theorem 2.** Suppose $q$ takes alternating strict signs at $2J$ cyclically ordered points of $\partial W$. Then on each sufficiently close fixed outer parallel curve $t=\lambda>0$, for all sufficiently large $n$, $v_n$ takes alternating strict signs at $2J$ cyclically ordered points. If $\partial W$ is analytic, the real normal derivative $\partial_\nu u$ has at least $2J$ zeros counted with multiplicity.

**Proof.** For large $n$ the wall $\partial W_n$ is a single Jordan curve. Indeed the connected core $\{t\le-\epsilon_n\}$ is in one component. Any other solid component is contained in the thin tubular neighborhood, where the physical solution is zero on its boundary and free inside. Comparison of its modulus with a strictly positive supersolution $\cos(2t)$ gives zero throughout that component, contradicting unique continuation in the exterior of $K_n\cup A_n$. Connected exterior and the boundary assumption now give the assertion.

Around the selected points take disjoint short wall arcs on which $q$ has the selected strict signs. For small fixed $\rho>0$, the inner parallel at $t=-\rho$ over each arc has $V$ of the opposite sign, by the first order boundary expansion. Use closed subarcs on which the sign is uniform. For $\rho$ fixed and $n$ sufficiently large, the same holds for $v_n/H_n$ there. The annulus between that inner parallel and $\partial W_n$ is free of material of the first configuration.

We show that each selected inner interval can be joined through its own strict sign to a regular zero on $\partial W_n$, meaning a point with nonzero normal derivative. This step ensures control of the cyclic order even when $\partial W_n$ is not a graph. Reverse the sign of $v_n$ and $V$ if necessary so that $q>0$ on the chosen arc, hence the inner interval has negative sign. Put $v=v_n/H_n$. Use local Cartesian coordinates with the arc a graph over $x$. Choose a fixed short interval $I=(x_1,x_2)$ projecting inside the selected arc, so the points of $t=-\rho$ above it lie in the selected inner interval for all small $\rho$.

Consider the components of $\{v<0\}$ in the open inner annulus which do **not** reach any strictly negative point of the selected inner interval. Here reaching a point means its closure contains the point, in which case continuity and strict sign give an actual path to it. Put $z=-v$ on the union of these components, zero elsewhere, also extending by zero beyond $\partial W_n$. In the chart $x\in I$, $-\rho<t<\rho$, this is a nonnegative subsolution $(\Delta+1)z\ge0$ with zero data at $t=-\rho,\rho$. One justification is to truncate $-v$ above a positive threshold on the chosen components and extend by zero. Locally near any nonzero value the component choice is constant, and near zeros the truncation vanishes. Convex truncation and then passage to zero threshold prove the assertion. The bottom trace is zero since $v$ is strictly negative there and the incident component was omitted.

By (2), for $n$ large with $\epsilon_n<\rho/4$ the lateral bound for $z$ is $C\rho$. Compare in the chart with
$$
 C'\rho\cos(\alpha t/\rho)
 \left(e^{-\beta(x-x_1)/\rho}+e^{-\beta(x_2-x)/\rho}\right).
$$
Take small fixed $\alpha>0$ and then $\beta>0$ sufficiently small. This is a supersolution since $|\nabla t|=1$, $\Delta t$ is bounded, and the negative second derivative in $t$ dominates the cross and horizontal terms. In particular on a fixed smaller $x$ interval we have
$$
                          z\le C\rho e^{-c/\rho}.                   \tag{3}
$$

Take a nonnegative test $\phi_\rho$ supported in that smaller chart and $|t|<\rho/2$, with fixed nonzero trace on $\partial W$ and second derivatives bounded by $C\rho^{-2}$. Use a fixed horizontal cutoff and a cutoff in $t/\rho$. The $C^2$ tests are valid by approximation, or directly using the zero-extension formula for (2). If there is no required connection, near every point of $\partial W_n$ on this support with $\partial_{\nu_n}v>0$, the inner negative component belongs to the chosen union. Thus the nonnegative measure $(\Delta+1)z$ contains the wall density $(\partial_{\nu_n}v)_+$ on the support, by Green's formula on the open part of strict sign as in (8) of the wall argument. Consequently
$$
 \int_{\partial W_n}\phi_\rho\,\partial_{\nu_n}v\,dS
       \le\int z(\Delta+1)\phi_\rho\,dX\le C e^{-c/\rho}.            \tag{4}
$$
But the left side tends for fixed $\rho$ to $\int_{\partial W}\phi_\rho q\,dS$, a strictly positive number independent of $\rho$. Choose $\rho$ small first, then $n$ large. This proves the connection for every selected interval. The same $\rho$ works for the finite list.

The inner paths can be taken disjoint. Opposite signs are disjoint. If one sign component joined two selected intervals with the same sign, an arc between them with interior in that component would cut off an intervening opposite interval from $\partial W_n$. Indeed a simple arc in an annulus from one boundary circle back to it separates one of the two boundary subarcs from the other circle, by planar separation. Both subarcs contain an opposite interval. This contradicts the connections just proved. Paths can be chosen simple with endpoints on the boundaries and interiors in the open annulus, using small normal segments at the ends. Disjoint paths joining the two boundary circles preserve cyclic order, as seen by cutting along one path. Thus the selected regular zeros on $\partial W_n$ have alternating normal derivative signs in cyclic order.

At each of these points the exterior sign immediately across the wall is opposite to the inner sign. Its sign component in the annulus up to $t=\lambda$ must reach a nonzero point on that outer curve. Otherwise the solution there has zero trace on its entire boundary, including any added material, and comparison with $\cos(2t)$ in this thin collar forces it to vanish. Use the same separation argument on this outer annulus to retain the alternating order. This proves the first assertion.

If $\partial W$ is analytic, $u$ extends analytically through it, for example by [the local continuation argument](two-waves-through-a-layer-around-an-arbitrary-wall.md#2-a-fixed-distance-of-continuation-across-the-outer-wall) from the outside. Use the normal parametrization on $t=\lambda$. First let $n$ tend to infinity for fixed $\lambda$, then let $\lambda$ decrease to zero. A diagonal sequence of the traces divided by $\lambda$ converges smoothly to $\partial_\nu u$ by exterior convergence and the zero trace. Each approximant has at least $2J$ distinct zeros. The analytic limit is not identically zero by Cauchy uniqueness. Close to a zero of order $j$ of the limit the approximants have at most $j$ distinct zeros by Rolle's theorem. This gives the count including multiplicity. $\square$

## 2. The annulus and the exterior counts

The interval calculations in this section are in [check_signs_at_annular_crossing.py](check_signs_at_annular_crossing.py). The inputs $a_0,b_0$ are the exact long decimal centers in that file. Use the box of half-widths $r_a=10^{-47}$ and $r_b=10^{-48}$ about them. Define
$$
         D_n(a,b)=J_n(a)Y_n(b)-Y_n(a)J_n(b).
$$
The code checks on the whole box that
$$
 \begin{aligned}
 -(\partial_a D_{170})r_a &>
       |D_{170}(a_0,b_0)|+|\partial_b D_{170}|r_b,\\
 -(\partial_b D_{179})r_b &>
       |D_{179}(a_0,b_0)|+|\partial_a D_{179}|r_a .
 \end{aligned}                                                       \tag{5}
$$
These interval comparisons use lower bounds on the left and upper bounds on the right. Thus $D_{170}$ has opposite strict signs on the two $a$ faces and is strictly decreasing in $a$. Its unique root is a continuous function of $b$. Along that graph $D_{179}$ has opposite signs at the two $b$ ends. This gives a simultaneous root by the intermediate value theorem. All other determinants of orders 0 through 189 exclude zero on the box. Higher orders are excluded by $b<190$ and the angular energy term. Each radial Dirichlet solution space has dimension at most one by ODE uniqueness, so the real multiplicity at the root is four.

For the interval enclosures at any order $0\le n\le520$, evaluate $(J_n,Y_n,J'_n,Y'_n)$ at the box centers by ball arithmetic and $J'_n=nJ_n/x-J_{n+1}$, likewise for $Y_n$. The first order system for these four entries has maximum absolute row sum below 12 for $x\ge169$ by Bessel's equation. The change of the vector in maximum norm is at most $24r$ times the initial norm on a box of half-width $r$ here, by $e^{12r}-1\le24r$. This justifies the enlargement in the script.

For the disk of radius $b$ use incidence at angle zero. By the [disk calculation](a-thin-layer-with-one-opening.md) its real normal derivative, multiplied by $\pi b/2$, is
$$
        G(\theta)=\sum_{n\in\mathbb Z} g_{|n|}e^{-in\theta},\qquad
        g_n=\operatorname{Re}\frac{i^{n-1}}{J_n(b)+iY_n(b)} .
$$
Choose $M=520$. The check $Y_M<Y_{M-1}<0$ and the recurrence $Y_{n+1}=(2n/b)Y_n-Y_{n-1}$ give $|Y_{M+j}|\ge2^j|Y_M|$ for $j\ge1$, since $2M/b>3$. With $N=4096$, $\Delta=\pi/N$, the discarded terms contribute at most $2/|Y_M|$ to $G$ and $2\Delta(M+2)/|Y_M|$ to its derivative in $t$ at $\theta=2\pi j/N+\Delta t$.

On $|t|\le1$ use Taylor polynomials of degree $p=20$ for the finite Fourier sum. The coefficients at the centers are computed by the discrete Fourier transform with factors $(-in\Delta)^l/l!$ at degree $l$. Frequencies do not overlap since $2M<N$. With $S=2\sum_{n=0}^M|g_n|$, the additional remainder bounds for value and $t$ derivative are respectively
$$
             S\frac{(M\Delta)^{p+1}}{(p+1)!},\qquad
             S\frac{(M\Delta)^{p+1}}{p!}.
$$
This follows by Taylor's theorem on real segments for each exponential. The script covers $[0,\pi]$ by the half-cells at the endpoints and full cells in between. On a tested interval either the value enclosure excludes zero or the derivative enclosure excludes zero and strict endpoint signs determine the count. Otherwise subdivide. Assertions require every test to terminate with a strict decision.

There are **158** simple zeros on the open semicircle, with nonzero endpoint values. Evenness gives **316** zeros in a full turn. The box sign checks and count were also repeated with $N=8192$, $p=24$ and increased working precision, with the same result.

## 3. Contradiction

If Theorem 1 failed, take matches with $\delta\downarrow0$, rotating each configuration so its incident wave is $e^{iX_1}$. Apply Theorem 2 to the **real part alone**. Its normalized limit extends throughout the limiting annulus by doubling and has zero trace on both circles, by the inner barrier in Section 4 of the wall argument and (2) above. It has norm one on $B$. Its nonzero outer derivative is therefore a real trigonometric polynomial with frequencies only $\pm170,\pm179$.

This polynomial has at least 340 sign changes. Otherwise let $\theta_1,\ldots,\theta_{2l}$ be all its sign changes, $l<170$. The product $\prod_{j=1}^{2l}\sin((\theta-\theta_j)/2)$ is a real trigonometric polynomial of degree at most $l$, with exactly the same sign changes. Use 1 if the list is empty. Up to a sign its product with the derivative has strictly positive integral, contradicting orthogonality. Theorem 2 now gives at least 340 zeros of $G$ counted with multiplicity. The certified count is 316. $\square$

**What worked.** The derivative on the moving wall is signed. Small components supplied from far away could have the wrong sign, even at arbitrarily small scales. Estimate (4) bounds their *total* contribution and supplies paths in the correct order. The high angular orders then give a count independent of the normalized limiting coefficients.

**What did not work.** Counting zeros of an arbitrary combination of both exterior waves can give many more zeros than needed at lower angular orders. Here the annulus excludes all low orders for a single chosen real part. This use of the high orders does not cover arbitrary annuli or arbitrary regions of disagreement.
