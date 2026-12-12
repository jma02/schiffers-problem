# Exact matching forces an extra range of exponentially small angular coefficients

The [sharp estimate for the annulus](sharp-error-after-calibrating-two-waves.md) detected one negative angular order of the second input. An array could try to cancel that order too. Here we derive a necessary condition on **both signs of both inputs** without imposing a design on the array. This uses the quadratic terms in the two moving boundary conditions.

## 1. Result

Work at $k=1$ in the plane. Use the [crossing of the orders 1 and 20](two-prescribed-annulus.md) at $a\simeq19.9098813$, $b\simeq26.1975756$. Write
$$
 \phi_m=J_{|m|}(r)e^{im\theta},\quad
 Z_j=c_jJ_j+s_jY_j,\quad Z_j(a)=Z_j(b)=0,\quad
 p_j^0=(c_j+i s_j)\phi_j,\qquad j=1,20,
$$
where $c_j,s_j$ are real and $c_j^2+s_j^2=1$. Then the reference total fields for either disk are $Z_j(r)e^{ij\theta}$.

Let $M\to\infty$ through integers, and let $K,W$ have radial graphs tending in $C^2$ to the circles $a,b$ respectively. Take two regular Helmholtz solutions $p_j$ on $B_{8M}$ and write $f_j=p_j-p_j^0=\sum_m f_{j,m}\phi_m$. On a sufficiently large fixed $\overline B_L$ with $L>b^2/a$ and on the growing disk assume
$$
 \max_j\|f_j\|_{C(\overline B_L)}\le
       \exp(-(1-o(1))M\log M),\qquad
 \max_j\|p_j\|_{L^\infty(B_{8M})}\le \exp(o(M)).                   \tag{1}
$$

**Theorem.** Suppose the outgoing corrections $S_K p_j,S_W p_j$ agree outside $W$ for both $j=1,20$. For any sequence $|m|/M\to u$ with $0<u<2$,
$$
 \limsup_{M\to\infty}\frac{1}{M}\log |f_{j,m}|
       \le u\log(u/2),\qquad j=1,20 .                              \tag{2}
$$
Use $\log 0=-\infty$. Below $u=1$ the left side is already $-\infty$ by (1). The new conclusion covers $1\le u<2$. On each closed subinterval of $(0,2)$ the coefficients are uniformly exponentially small, by subsequence extraction. At $|m|/M\to1$, for instance, they are bounded by $\exp(-(\log 2-o(1))M)$.

**Consequence for prescribed plane waves.** In two configurations $A\cup K,A\cup W$ let the same auxiliary obstacles be outside $\overline B_{8M}$ with the central fluid region connected to infinity. Let $p_j$ be the two actual inputs at $K$, including the plane waves and all radiation from $A$. Equality of both full complex patterns gives the two equalities in the theorem by Rellich uniqueness and Green representation on the common boundaries. Thus under (1), for every order $|m|/M\to u\in[1,2)$ the array must supply the negative of the corresponding plane-wave coefficient of modulus one, up to the error in (2). This includes opposite directions.

For example, allow the separated disks of (4) in the [sharp estimate](sharp-error-after-calibrating-two-waves.md) with $M$ comparable to $\sqrt R$, at arbitrary positions in the distant annulus. The second bound of (1) follows from the first by the estimate (5) there applied to the plane wave and the bounded central response. The theorem requires no estimates on individual returned coefficients. It applies also to other ways of preparing the two local fields.

## 2. Keeping track of the angular orders

We recall why analytic Taylor expansions about the two disks can be used even for a sequence of matching walls without a prescribed rate. By [continuation across the first wall](continuation-through-the-inner-wall.md) and the [one-wave equations in Section 5](two-prescribed-annulus.md), the graphs for any nearby exact match are analytic functions of $p_1$ on $\overline B_L$ and one real scalar $g$. With $p_1=p_1^0$ this scalar parametrizes a curve of circles on which order one agrees. The inner radius has nonzero derivative and the slope of the curve differs from that for order 20.

To fix $g$ it suffices to use the order-20 outgoing coefficient of $(S_K-S_W)p_{20}$. At the reference its derivative along that scalar is nonzero. Indeed for the disk of radius $s$ the multiplier is $-J_{20}(s)/H_{20}^{(1)}(s)$, with nonzero derivative by the Wronskian. The difference vanishes on the order-20 curve, so its kernel in the two real radius variables is precisely the tangent to that curve. Take a real linear component with nonzero derivative and use the implicit function theorem. This gives candidate walls analytic in the pair of inputs. The outgoing traces at a fixed $b<r_0<L$ are analytic as well, by the [layer equation argument](escaping-arrays-and-diffraction.md). Only the necessity of these candidates for a match is used.

The parametrization commutes with rotations $p_j(r,\theta)\mapsto e^{-ijt}p_j(r,\theta+t)$ acting by angular translation on the graphs. Both the first-wave scalar and the order-20 coefficient used to fix it are invariant, and the normalized equations are locally unique. Use four rows $j=1,-1,20,-20$ in that order, with negative labels denoting the complex conjugate fields. Thus $f_{-j,m}=\overline{f_{j,-m}}$ for $j>0$. The radial outgoing function in row $j$ is $H_n^{(1)}$ for positive labels and $H_n^{(2)}$ for negative labels. Denote it by $H_{j,n}$. Here $n$ is an absolute angular order.

The **relative order** of $f_{j,m}$ is $\ell=m-j$. Graph coefficients use their ordinary order. In the Taylor polynomials, relative orders add, by the rotation identity. More explicitly, complexify the real multilinear derivatives, treating a field and its conjugate as independent coordinates. A coefficient in row $j$ of relative order $\ell$ transforms by $e^{i\ell t}$. Applying the rotation identity to a multilinear term gives the product of the corresponding characters, proving the addition rule.

We record three estimates from (1).
* For $|m|\le 6M$, $|f_{j,m}|\le \exp(o(M))$ uniformly. On $r=7M$ the radial Fourier coefficient and its derivative are bounded by $C\exp(o(M))$ by interior estimates. To divide out $J_n$ use the Wronskian with $Y_n$ for $n=|m|$. At $r=7M$, $|Y_n|+|Y_n'|\le C/\sqrt M$ uniformly in this range. Indeed $v=\sqrt r\,Y_n$ satisfies $v''+Qv=0$, $Q=1-(n^2-1/4)/r^2$. For $n\ge1$ the energy $v'^2+Qv^2$ is increasing in $r$ for $r\ge7M$ and tends to $2/\pi$ for each $n$. There $Q$ is uniformly positive. Order zero follows from the fixed-order expansion.
* The sum over $|m|>6M$ in the fixed-disk norm is at most $\exp(-\sqrt{32}M\log M+O(M))$. For $n>6M$, in the variable $t=\log r$ the regular radial factor satisfies $v''=(n^2-e^{2t})v$ and is positive and increasing up to $2M$ by its behavior at zero. For $q=\sqrt{n^2-4M^2}$ we have $(e^{qt}(v'-qv))'\ge0$, so $J_n(r)/J_n(2M)\le(r/(2M))^q$ for $r\le L$. Use (1) at $2M$ and sum, noting $q$ increases by at least one per order.
* For $|m|\le6M$, the norm of each single term $f_{j,m}\phi_m$ on $\overline B_L$ is bounded by
$$
 \exp\big(-\max(M,|\ell|)\log M+o(M\log M)\big).                   \tag{3}
$$
Use the angular projection of the first bound of (1) and the fixed-disk Bessel series with the first estimate above. The shifts $j$ are fixed.

Suppose (2) fails along a subsequence with $1\le u<2$. Conjugating as needed, the violating coefficient is in a positive relative order with $\ell/M\to u$. For some fixed $\rho<2$ sufficiently close to $2$ we then have along that subsequence
$$
 \liminf \left(M^{-1}\log|f_{j,\ell+j}|+u\log(\rho/u)\right)>0.      \tag{4}
$$
Choose $\rho/2<\delta<1$ and $\rho<\mu<2\delta$. We take $\rho>1$. Retain only the input perturbations of relative orders $\delta M\le\ell\le5M$ in the four complexified rows. For these put
$$
 x_{j,\ell}=z^\ell J_{\ell+j}(b) f_{j,\ell+j},
 \qquad X=\|x\|_2,\qquad 0<z\le \frac{2\rho M}{e b},
$$
where the norm sums squares over orders and rows. From now on $M$ is large enough that $\ell+j>0$. We can choose $z$ so that
$$
 X=e^{-\sqrt M},\qquad
 \|x_{\ell\ge\mu M}\|_2\le e^{-cM}                                \tag{5}
$$
for some $c>0$. In fact at the upper endpoint the log of the Bessel weight divided by $M$ is $t\log(\rho/t)+o(1)$ for $t=\ell/M$, uniformly by Stirling's formula. Thus (4) gives exponential growth of at least one entry, while all entries with $t\ge\mu$ are exponentially small by the first coefficient estimate. Now decrease $z$ continuously until (5) holds.

## 3. The two trace equations in the retained orders

Use Taylor polynomials of fixed degree $k_0$ with $k_0\delta>6$, for the graphs and the outgoing traces. Subtract their reference values, use just the retained perturbations, discard output orders above $5M$, and multiply order $\ell$ by $z^\ell$. In these operations products of angular series are ordinary convolutions, with orders above $5M$ dropped. All new orders are at least $\delta M$.

**Error in the outgoing equality.** In the retained orders the weighted difference of the two outgoing perturbations on $r_0$ is bounded in $\ell^2$ by $\exp(-c_1 M\log M)$ for some $c_1>0$. Indeed the exact difference vanishes. The full Taylor remainder is bounded by $C\max_j\|f_j\|_{C(\overline B_L)}^{k_0+1}$ before weighting. Terms involving the tail $|m|>6M$ are negligible by the second estimate in Section 2, even at the maximal weight $\exp(5M\log M+O(M))$. For the remaining terms there are only polynomially many choices of indices. If any input has $\ell_i<\delta M$, then $\max(M,|\ell_i|)-\ell_i\ge(1-\delta)M$. Apply (3) and $\sum\ell_i=\ell$ to bound the weighted term. A factor of order above $5M$ cannot enter unless another has negative order. These estimates prove the assertion, also after any further factor $\exp(O(M))$.

Write the walls as $r=s\exp h_s$ for $s=a,b$. Denote the resulting weighted coefficients of $h_b$ by $H$, those of $h_a$ by $T$ **after also multiplying order $\ell$ by $\lambda^\ell$**, where $\lambda=a/b$. Use the same extra factor at $a$ for the regular and outgoing perturbations. Thus for $n=\ell+j$ the two regular trace vectors are $x$ and
$$
 x^a_{j,\ell}=\lambda^\ell \frac{J_n(a)}{J_n(b)}\,x_{j,\ell}.
$$
Define $y_b,y_a$ to be the outgoing perturbation traces transported from $r_0$ to the reference circles by their respective Hankel ratios with these weights. The outgoing equality gives
$$
 y_b=D y_a+e,\quad
 D_{j,\ell}=\lambda^{-\ell}\frac{H_{j,n}(b)}{H_{j,n}(a)},\qquad
 \|e\|_2\le\exp(-c_2 M\log M).                                    \tag{6}
$$
Indeed transport to $b$ costs at most $\exp(O(M))$. We transport finite Taylor coefficients only. There is no convergence assumption about expanding the physical scattered field on a circle that cuts the moving wall.

Let $A^s_j=sZ'_{|j|}(s)$, $A=A^b$, and let $\mathcal J$ be the diagonal matrix with entries $j$. Write $L_0$ for multiplication by $\ell$ and $\mathcal N=L_0+\mathcal J$. Set
$$
 C(\ell)=D_\ell A^a,\qquad C_j=\lambda^j A^a_j ,
$$
where $C$ is a constant vector. Write $\mathcal C T$ for the sequence $C(\ell) T_\ell$. For regular and outgoing traces let $R_s^J,R_s^H$ multiply the row by $sJ_n'(s)/J_n(s)$ and $sH_{j,n}'(s)/H_{j,n}(s)$ respectively. Uniformly on this band,
$$
\begin{aligned}
 &\|x^a\|_2\le e^{-c_3M} X,\qquad
 R_s^J=\mathcal N+O(M^{-1}),\quad R_s^H=-\mathcal N+O(M^{-1}),\\
 &D_{j,\ell}=\lambda^j\left(1+\frac{b^2-a^2}{4\ell}+O(M^{-2})\right).
                                                                    \tag{7}
\end{aligned}
$$
Indeed the fixed-argument [Bessel series](https://dlmf.nist.gov/10.2.E2) has leading term $(s/2)^n/n!$ with relative correction $-s^2/(4(n+1))+O(n^{-2})$. In the [second-kind series](https://dlmf.nist.gov/10.8.E1) the leading term $-(n-1)!(2/s)^n/\pi$ has relative correction $s^2/(4(n-1))+O(n^{-2})$. The derivative estimates follow from the order recurrence. The first relative correction in $D$ is the same for all four rows.

The Dirichlet equations through degree two, with all higher terms included in $Q_s$, are
$$
\begin{aligned}
 0&=x+y_b+A H +H(R_b^J x+R_b^H y_b)+Q_b,\\
 0&=x^a+y_a+A^a T+T(R_a^J x^a+R_a^H y_a)+Q_a .                    \tag{8}
\end{aligned}
$$
The terms $Q_s$ have degree at least three in the displayed trace and graph variables, with multilinear operator norms at most a fixed power of $M$. In fact expand in the log displacement with radial derivative $r\partial_r$. The second log derivative of $Z_j$ vanishes at either circle by its radial equation, so there is no pure graph square in (8). Higher log derivatives of the normalized radial functions are polynomially bounded by (7) and the radial equations. Each convolution costs at most $C\sqrt M$ in $\ell^2$ by Young's inequality. The extra weight at $a$ is multiplicative, just as $z^\ell$ is.

For a justification of the trace calculation, first vary finitely many physical input harmonics with a real parameter. At each degree the graphs have finitely many harmonics by the rotation identity. Construct the outgoing Taylor terms recursively by solving on each reference disk with boundary data given by expansion of the zero trace. Each term is a finite Hankel sum defined on a full collar of the circle. The residual on the physical graph is of order $k_0+1$ in the parameter. Uniform boundedness of the exterior solution map from continuous graph data to the trace at $r_0$ proves that these are the correct Taylor coefficients. Polarization and complexification give the same polynomial identities for our retained arguments. Terms of degree above $k_0$ in those arguments have order above $5M$, so (8) is exact in the truncated operations.

We need the following four columns to be independent.
$$
                  A,\quad C,\quad \mathcal J A,\quad \mathcal J C .
                                                                    \tag{9}
$$
Dividing each row by $A_j$ gives the rows $(1,t_j,j,jt_j)$ with $t_j=\lambda^j aZ'_{|j|}(a)/(bZ'_{|j|}(b))$. The [interval calculation](check_quadratic_band.py), using the [certified crossing box](check_center_value.py), puts their determinant strictly between $16927$ and $16928$. For that calculation one may take $Z_m(s)=-\Im(\overline{H_m^{(1)}(a)} H_m^{(1)}(s))/|H_m^{(1)}(a)|$.

We first show
$$
 \|(H,T,y_b,y_a)\|_2=O(X),\qquad \|(H,T)\|_2\ge cX.                \tag{10}
$$
For the linear part of (6), (8), eliminate $y_b,y_a$. The two columns on $H_\ell,T_\ell$ are $A,-C(\ell)$ and have a uniformly bounded left inverse by (7), (9). The two traces are recovered with bounded coefficients too. For the nonlinear equations split the retained orders into successive blocks $[q\delta M,(q+1)\delta M)$, starting with $q=1$. Within each block all products of two or more perturbations depend only on earlier blocks. Thus the first bound in (10) follows by induction. Products of previously bounded variables cost at most $M^d X^2=o(X)$ for a fixed $d$, and there are boundedly many blocks. The eliminated equation is now $x+AH-\mathcal C T-Dx^a=o(X)$, which proves the second bound. This step does not assume a small weighted norm of the Taylor series for the walls.

## 4. The two quadratic expressions cannot both disappear

In quadratic terms we may now replace
$$
 y_a\ \text{by }-A^a T,\quad
 y_b\ \text{by }-\mathcal C T,\quad
 x\ \text{by }-AH+\mathcal C T .
$$
The errors in these replacements have norm at most $C e^{-c_3M}X+M^d X^2$ by (6)–(10), after decreasing $c_3$ and increasing $d$ if necessary. Thus after multiplication by another perturbation, even allowing polynomial losses, they contribute $o(X^2)$. The derivative errors in (7) cost $O(M^{-1}\sqrt M X^2)=o(X^2)$. Subtract $D$ times the inner equation from the outer one, with $D$ acting on the **output** of each convolution. This gives
$$
\begin{aligned}
 0={}&x-Dx^a+AH-\mathcal C T\\
     &+ H\mathcal N(-AH+2\mathcal C T)
       -\mathcal C(T L_0 T)-\mathcal J\mathcal C(T^2)+o(X^2).
                                                                    \tag{11}
\end{aligned}
$$
Here $T L_0 T$ means the product of $T$ with $L_0 T$. All error norms are in $\ell^2$ on the retained orders.

Let $P_\ell:\mathbb C^4\to\mathbb C^2$ kill $A,C(\ell)$ and send $\mathcal J A,\mathcal J C$ to the first and second coordinate vectors. These maps are uniformly bounded by (9). In fact $P_\ell=P_\infty+O(M^{-2})$, where $P_\infty$ uses $C$ in place of $C(\ell)$. By (7) the $1/\ell$ correction to $C(\ell)$ is a scalar multiple of $C$ and can be divided out before inverting. Thus $P_\ell C(k)=O(M^{-2})$ for **all** retained input orders $k$. In (11) each term with a derivative $L_0$ therefore vanishes after projection or costs at most $C M^{-2} M\sqrt M X^2$. For the $\mathcal J$ terms we can replace $\mathcal C$ by multiplication by $C$, at cost $O(M^{-1}\sqrt M X^2)$. Consequently
$$
 P_\ell(x-Dx^a)_\ell
   = \big((H^2)_\ell,(T^2-2HT)_\ell\big)+o(X^2).                   \tag{12}
$$

The two products on the right start at order $2\delta M$. In that range the left side has norm at most $Ce^{-cM}=o(X^2)$ by (5), (7). We check that discarding orders above $5M$ did not hide any significant part of the products. Applying the same linear left inverse as in (10) just at orders $\ell\ge\mu M$ gives
$$
 \|(H,T)_{\ell\ge\mu M}\|_2\le C e^{-cM}+M^d X^2.
$$
Since $2\mu<4$, every product above $5M$ includes a factor from this tail. Its contribution is $o(X^2)$ by the convolution bound. Hence the full pair of products has norm $o(X^2)$.

This is impossible. At a point of the unit circle regard $H,T$ as the two trigonometric polynomials with the indicated coefficients. On complex numbers the pair $H^2,T^2-2HT$ has no common zero except $(0,0)$. By compactness and homogeneity,
$$
 |H^2|^2+|T^2-2HT|^2\ge c(|H|^2+|T|^2)^2 .
$$
Integrate with normalized measure and apply Cauchy-Schwarz and Parseval. The norm of the products is at least $c'\|(H,T)\|_2^2\ge c''X^2$ by (10). This contradiction proves (2).

**Calculation check.** The [script](check_quadratic_band.py) also solves the exact linear two-circle equations at one relative order with prescribed graph coefficients and projects the quadratic trace at twice that order. It tests four amplitude pairs, including a complex pair. The largest absolute error against the two limiting expressions in (12) was less than $0.153$ at order $512$ and less than $0.010$ at order $8192$. Direct high-order evaluations of $Y_n$ gave indeterminate intervals in this test. Starting the Hankel recurrence at orders 63 and 64 gave enclosing intervals throughout. These finite tests check the quadratic calculation. The proof of (2) uses the uniform estimates above.

**What worked.** The two linear wall variables can absorb two combinations of the four rows. After eliminating them, the order shifts $1,-1,20,-20$ leave two independent quadratic equations. Keeping both equations prevents cancellation even for complex angular coefficients distributed over many orders.

**What remains.** The argument separates the orders present in the input from the orders of products of two perturbations. It gives no strictly negative exponent at $u=2$, where this separation can fail. It also requires the preparation and growing-disk bounds (1). It does not exclude exact two-wave matching for arbitrary obstacles.
