# A spectral test on two measured patterns in dimensions three and higher

Fix a known bounded Lipschitz open set $K\subset\mathbb R^n$, $n\ge3$, with connected exterior $\mathbb R^n\setminus\overline K$. We use sound-soft obstacles with $C^2$ boundary and connected exterior. Only the true obstacle $D$ has to lie in $\overline K$. There is no bound on the number of components of either obstacle, and no restriction on the size or location of the competitor. Use coordinates $kx$ so the wavenumber is one. In original coordinates the spectral comparison below is with $k^2$.

Prescribe two distinct unit directions $d_1,d_2$. Let $F_j$ be the complex far field at all observation directions for incidence $e^{id_j\cdot x}$. For $z=(z_1,z_2)\in\mathbb C^2$ define
$$
   P_z(x)=\Re\left(z_1 e^{id_1\cdot x}+z_2 e^{id_2\cdot x}\right),
   \qquad F_z=z_1 F_1+z_2 F_2 .
$$
In particular $F_z$ is the combination of the two measured patterns. We do **not** take its real part. Regard the coefficient space as a real space of dimension four. Use any fixed open ball $B$ of positive radius to measure $P_z$.

**Theorem.** Let $\lambda_r(K)$ denote the $r$-th Dirichlet eigenvalue counted with multiplicities. Suppose
$$
                   1\le r\le4,\qquad \lambda_r(K)>1 .
$$
There exists $\epsilon>0$ depending only on $K,B,n,r$ with the following property. Suppose on some real $r$-dimensional subspace $L\subset\mathbb C^2$ the map $z\mapsto P_z$ is injective and
$$
       \|F_z\|_{L^2(S^{n-1})}<\epsilon\,\|P_z\|_{L^2(B)}
                           \qquad (0\ne z\in L).                    \tag{1}
$$
Then the two prescribed patterns identify $D$ against every admissible competitor.

Both norms squared are explicitly given real quadratic forms on four coefficients. Equivalently their difference $\|F_z\|^2-\epsilon^2\|P_z\|^2$ must have at least $r$ negative eigenvalues. The threshold here is qualitative. No choice of a later direction is involved.

Some consequences illustrate the normalization.

* If $\lambda_2(K)>1$, sufficiently small scattering of **just one** of the plane waves gives uniqueness. In this case that wave alone suffices. Use the two quadratures $L=\{(z_1,0)\}$. The lower bound on the incident norm for $|z_1|=1$ is uniform by compactness. This conclusion applies at any incidence, and with two waves it includes exact opposition.
* Suppose $|d_1+d_2|\ge\delta>0$ and set
$$
       \tau=|d_2-d_1|/2,\qquad
       G_0=(F_1+F_2)/2,\qquad G_1=(F_2-F_1)/(2i\tau).
$$
For $\lambda_2(K)>1$ it suffices that the **minimum** of $\|A G_0+B'G_1\|_2$ over $|A|^2+|B'|^2=1$ be sufficiently small. For $\lambda_4(K)>1$ it suffices that $\|G_0\|_2+\|G_1\|_2$ be sufficiently small. These thresholds may depend on $\delta$ but are uniform as the directions coalesce. Indeed the real parts of the corresponding incident combinations have a positive lower norm bound for unit coefficients, by the independence and limiting calculation below. For the minimum use the two real dimensions of all complex multiples of the minimizing combination.
* When $d_2=-d_1$ the rank of $z\mapsto P_z$ is two. At $\lambda_1(K)>1$ any sufficiently small normalized complex combination also suffices, without an angle restriction. To see this, use the average and divided difference above. The complex incident norm of a unit combination has a uniform lower bound by the explicit formula in Section 1, including at coincidence. Choose a constant phase so its real part has at least $1/\sqrt2$ of that norm, then take a real line in (1).

## 1. Compactness of the real incident fields

Allow the directions and coefficients to vary. Every sequence of $P_z$ of norm one in $L^2(B)$ has a subsequence converging smoothly on compact sets to a nonzero free solution $P$ depending on at most two linear coordinates. In particular the zero set has measure zero, and **every connected component of $\{P\ne0\}$ is unbounded**.

For this assertion only, replace $d_2$ by $-d_2$ and $z_2$ by $\bar z_2$ when the dot product of the directions is negative. This preserves $P_z$. It makes no assertion about the measured fields. Use the new directions in the following calculation. If they coincide exactly, the two real coordinates are just the cosine and sine coefficients for one direction, bounded by independence on $B$. Otherwise put
$$
        c=(d_1+d_2)/2,\qquad e=(d_2-d_1)/(2\tau).
$$
Then $e\perp c$ and $|c|\ge 1/\sqrt2$. The real incident space consists of
$$
    \Re\left[e^{ic\cdot x}
          \left(A\cos(\tau e\cdot x)+ B'\frac{\sin(\tau e\cdot x)}{\tau}
          \right)\right],\qquad A,B'\in\mathbb C .                 \tag{2}
$$
This formula includes the limit $\tau=0$ with quotient $e\cdot x$. For each fixed $e\cdot x$ variation of $c\cdot x$ detects both quadratures of the parenthesis. Thus the four real coefficient functions are independent also at the limit, by analyticity from $B$. Compactness of the frames and frequencies gives a bound on the coefficients in (2), proving the convergence assertion. Without the replacement of directions the same argument works under $|d_1+d_2|\ge\delta$. For the complex version no lower bound on $|c|$ is needed. Finally there is a nonzero direction perpendicular to both limiting coordinates since $n\ge3$. A line in this direction through a point where $P\ne0$ stays in the same component. This is the dimensional step of the proof.

## 2. Selecting one real field by interior orthogonality

If the conclusion fails, take examples indexed by $j$ with (1) for thresholds tending to zero and distinct matching competitors. Denote by $w_j(z)$ the **complex outgoing** scattered field for the combination of the two original illuminations. Extend the complex total field by zero on the material, so $w_j(z)$ is minus that complex incident field there. The real total field is
$$
                   U_j(z)=P_z+v_j(z),\qquad v_j(z)=\Re w_j(z).
$$
The two summands on the right are real and the total field is zero on the material. We take care with the radiation condition since $v_j(z)$ itself need not be outgoing.

Choose a real orthonormal eigenbasis of the Dirichlet Laplacian of $K$. In the $r$-dimensional space in (1), impose $r-1$ real linear conditions making $v_j(z)$ orthogonal on $K$ to the first $r-1$ eigenfunctions. Choose a nonzero solution and normalize by $\|P_z\|_{L^2(B)}=1$. This is possible by injectivity. Suppress $z$ and write $P_j,U_j,v_j,w_j$ for this choice. Then $P_j\to P$ as in Section 1 after extraction, and the far field of $w_j$ tends to zero in $L^2$. The individual complex coefficients need not stay bounded.

**Exterior fact.** For these choices $v_j$ outside a fixed ball is the sum of an outgoing solution and an entire solution tending smoothly to zero on compact sets. The outgoing part has far field tending to zero in $L^2$.

Here are details, with far fields defined by the coefficient of $e^{i|x|}|x|^{-(n-1)/2}$. For any outgoing $w$ with far field $F$, $\bar w$ is incoming with coefficient $\bar F$. Use the entire Herglotz integral $H(x)=\int_{S^{n-1}}e^{i x\cdot\omega}g(\omega)\,dS(\omega)$. Its incoming and outgoing coefficients at $\theta$ are respectively
$$
        (2\pi)^{(n-1)/2}e^{i\pi(n-1)/4}g(-\theta),\qquad
        (2\pi)^{(n-1)/2}e^{-i\pi(n-1)/4}g(\theta).
$$
These follow by stationary phase at the minimum and maximum of $\theta\cdot\omega$ on the sphere, with Hessians $+I,-I$ in orthonormal coordinates. Differentiation radially gives the same leading terms times $-i,i$. Choose $g$ so the incoming coefficient is $\bar F$. The far fields here are smooth for each fixed obstacle by exterior representation, so these asymptotics give the outgoing condition for $\bar w-H$ for each index. No uniform error estimate in stationary phase is used. The outgoing part of $\Re w$ is $(w+\bar w-H)/2$ with far field bounded in norm by $\|F\|_2$, and the other part $H/2$ has every fixed derivative bounded by $C_n\|F\|_2$ by Cauchy–Schwarz. This proves the fact.

**Claim.** The selected $v_j$ tend to zero strongly in $H^1$ on every fixed ball.

Take a ball $B_M(0)$ enclosing $\overline K$ with a free annular margin of width at least three. Divide $U_j,P_j,v_j$ by
$$
                        t_j=\max(1,\|v_j\|_{L^2(B_M)}) .
$$
Indicate the quotients by hats. By interior estimates they are bounded with all derivatives on compact subsets of the free margin. On the inside, testing the equation for $\widehat U_j$ with a cutoff squared times the field gives uniform local $H^1$ bounds for its zero extension. Use the exterior fact and the outgoing Green representation on a fixed sphere inside the free margin. The Cauchy data there of the outgoing parts have smooth subsequential limits and the entire parts tend smoothly to zero. The representation passes the far field to the limit and gives smooth convergence on compact sets outside that sphere. The limit is outgoing with zero far field and hence zero by Rellich. These assertions about outgoing limits refer to $\widehat v_j$ after subtraction of the small entire parts. In particular the compactness extends across $\partial B_M$.

After extraction write $\widehat v_j\rightharpoonup v$ in local $H^1$, with strong local $L^2$ convergence. The free equation and connectedness give $v=0$ throughout $\mathbb R^n\setminus\overline K$. Hence $v|_K\in H^1_0(K)$ by the Lipschitz hypothesis. On $B_M$ put
$$
       Q(f,g)=\int_{B_M}(\nabla f\cdot\nabla g-fg),\qquad Q(f)=Q(f,f)
$$
for real functions. Integration by parts using the zero trace on the material gives
$$
 Q(\widehat U_j)=\int_{\partial B_M}\widehat U_j\partial_\nu\widehat U_j ,
 \qquad
 Q(\widehat P_j,\widehat U_j)=\int_{\partial B_M}\widehat U_j\partial_\nu\widehat P_j .
$$
The second identity is on the full ball, since $\widehat P_j$ is free there. Subtract twice the second identity from the first and add $Q(\widehat P_j)$. As $\widehat v_j$ and its derivatives tend to zero on the sphere and $\widehat P_j$ is bounded there, we obtain
$$
                      Q(\widehat v_j)\to0 .
$$
Lower semicontinuity and the orthogonality imposed above give
$$
        0\ge Q(v)\ge(\lambda_r(K)-1)\|v\|_{L^2(K)}^2 .
$$
Thus $v=0$. Strong $L^2$ convergence and the energy limit give strong $H^1$ convergence. In particular $t_j=1$ eventually, since any larger value would give unit normalized $L^2$ norm. The same argument or the exterior convergence proves the claim on larger balls. Subsequence extraction throughout suffices for the contradiction.

## 3. From the small real correction to uniqueness

We give the argument because $P$ may have many zero surfaces and need not itself be one of the complex incident waves. The key facts from Section 2 are
$$
       U_j=P_j+v_j\to P\quad\text{in local }H^1,\qquad
       v_j=-P_j\text{ on }D_j .
$$
First $|D_j|\to0$ since $P\ne0$ almost everywhere. For any compact set outside $\{P=0\}$ let $\chi$ be a smooth compactly supported function equal to one near the set with support still outside the zeros. Then
$$
                  h_j=-\chi v_j/P_j\longrightarrow0
                               \quad\text{in } H^1
$$
and $h_j=1$ a.e. on material in that set. These functions allow testing the equation through the material away from the limiting zeros.

We need a common ball for all matching competitors. For this purpose take any one original plane wave with total field $T_j$, again extended by zero. It has uniformly bounded local $L^2$ norms. Otherwise take the norm on $B_M$ tending to infinity and divide by it. Interior compactness and the exterior representation on the free margin give a local weak $H^1$ and strong $L^2$ limit of norm one on $B_M$, outgoing in the far exterior since the normalized incident term tends to zero. The imaginary flux on $\partial B_M$ is zero before passage to the limit by Green's formula for each total field, so the outgoing limit vanishes outside by Rellich. For any smooth test $\varphi$ with compact support off $\{P=0\}$, take the cutoffs above for its support. The tests $\varphi(1-h_j)$ vanish on the material and tend strongly to $\varphi$ in $H^1$. Thus the limit is a free solution off $\{P=0\}$. Every component there reaches infinity by Section 1, so the limit is zero almost everywhere, a contradiction. A bound on $B_M$ gives the other local bounds by the same representation.

Consequently the scattered field for this plane wave is uniformly $O(|x|^{-(n-1)/2})$ beyond $B_{2M}$ by the exterior representation. At a farthest point of a matching competitor $H_j$ outside this ball, the total field of $D_j$ vanishes. Indeed the ray outwards reaches infinity and the competitor's local exterior side there belongs to the unbounded common exterior, where the fields agree by Rellich and continuation. This would require scattered modulus one. Thus all the competitors lie in a fixed ball.

For completeness let $G_j$ be the unbounded common exterior. If $H_j\subset D_j$ strictly, a nonempty open component of $\operatorname{int}D_j\setminus H_j$ carries a nontrivial Dirichlet eigenfunction at one, by restricting the competitor's total field for a matched plane wave. This contradicts $|D_j|\to0$ by Faber–Krahn. Otherwise choose a nonempty component $\Omega_j$ of $(\mathbb R^n\setminus D_j)\setminus\overline{G_j}$ containing an interior point of $H_j$ outside $D_j$. The real field $U_j$ vanishes on its boundary. This uses just one pattern if the coefficients involve only that plane wave. Its restriction is nontrivial by continuation, since the incident real field is nonzero and cannot decay at infinity. The latter follows by averaging the squared finite exponential sum with equal frequencies collected. Here and in the preceding case, membership of the restriction in $H^1_0$ follows by truncating the real and imaginary parts away from zero on the bounded region and using continuity of the zero traces. Faber–Krahn gives $|\Omega_j|\ge c_n>0$.

The functions $W_j=\mathbf1_{\Omega_j}U_j$ have bounded $H^1$ norms by the eigenfunction identity and are supported in a fixed ball. A strong $L^2$ limit $W$ on a subsequence is nonzero: $U_j\to P$ there and the integral of $|P|^2$ over any set of volume at least $c_n$ is bounded below by a positive number, since $P\ne0$ almost everywhere. But $W/P$ off the zeros of $P$ belongs locally to $H^1$ and takes values in $\{0,1\}$ a.e. by pointwise subsequential convergence. Its gradient vanishes by differentiating its square. On each component it is constant, hence zero because the component is unbounded and $W$ has bounded support. This contradiction proves the theorem.

**What worked.** Real orthogonality removes the low Dirichlet modes of the enclosing set before taking any limits. The measured far field controls the incoming term created by taking real parts. One controlled real field then suffices because its limiting incident function has no bounded component of nonzero values.

**Limit of the result.** Condition (1) requires small measured scattering in the indicated number of independent real directions. There is no proof here that an arbitrary matching pair satisfies that condition. In two dimensions a real combination of two plane waves can have bounded nodal domains. For instance $\cos x_1+\cos x_2$ has bounded diamond-shaped ones.

[Checks](check_spectral_pattern_test.py) test the real normalization, the radiation signs and the energy identity. The compactness argument is analytic.
