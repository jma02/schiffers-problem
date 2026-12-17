# Five eigenvalues and the volume required for a two-wave match in three dimensions

**Theorem 1.** Let $D_1,D_2$ be distinct bounded sound-soft obstacles in $\mathbb R^3$, with $C^2$ boundaries and connected exteriors $E_i$. They may have several components. Suppose their full complex patterns agree at the same $k>0$ for two prescribed distinct plane waves, including possibly opposite directions. Let $G$ be the unbounded component of $E_1\cap E_2$. Each nonempty component $C$ of either $E_i\setminus\overline G$ satisfies
$$
                   |C|>2.24\,\frac{4\pi}{3}\left(\frac{\pi}{k}\right)^3 .
                                                                       \tag{1}
$$
In particular two prescribed directions distinguish a nested pair whose difference in volume is at most the right side. For a connected common exterior it suffices that every connected component of the two open material differences be this small. When the common exterior is disconnected, $C$ can include fluid cut off from infinity.

This improves the [earlier factor 2.043](fourier-volume-bound-for-two-waves.md). The proof estimates the fifth eigenvalue even when it is simple.

**Theorem 2.** For any bounded nonempty open $\Omega\subset\mathbb R^3$, with Dirichlet eigenvalues numbered from one and counted with multiplicity,
$$
         |\Omega|\lambda_5(\Omega)^{3/2}>2.24\,\frac{4\pi^4}{3}.       \tag{2}
$$

Here is the reduction to (2). A nonempty $C$ exists after exchanging the obstacles if necessary, since the solids are regular open and distinct. Each such $C$ is bounded. Restrict the two total fields for $D_i$ to $C$. They vanish continuously on $\partial C$. On the native wall this is the boundary condition. The other boundary points lie on $\partial G\cap E_i$, on the other obstacle, so use equality of the fields in $G$ by Rellich's lemma and approach from $G$. Each real component $w$ belongs to $H^1_0(C)$ by finite energy and approximation with $(w-\epsilon)_+-(-w-\epsilon)_+$, which has compact support in $C$ and converges in $H^1$ by the Sobolev chain rule.

The four real and imaginary parts are independent, as in the [four-field argument](two-prescribed-eigenspaces.md). Indeed a vanishing real combination continues to $E_i$ as the real part of a complex combination of total fields. The incident real part decays, hence vanishes by averaging along rays against its distinct frequencies. The outgoing combination is then purely imaginary, so is also incoming and zero. The incident combination alone vanishes on the whole native wall. Along any line perpendicular to the difference of the incident directions it is a constant times one exponential. Following lines from inside the material to the wall forces it to vanish throughout the material, hence identically. This proves independence even at opposition. The first Dirichlet eigenvalue of a connected open set is simple, so $k^2$ has at least one lower eigenvalue and $\lambda_5(C)\le k^2$. This gives (1).

## 1. How five low eigenvalues force a larger heat trace

Scale so that $\lambda_5\le1$. Put
$$
            Z_\Omega(t)=\sum_i e^{-t\lambda_i},\qquad
            R_2(z)=\sum_i(z-\lambda_i)_+^2 .
$$
We use the monotonicity of $z^{-7/2}R_2(z)$, a case of the [Riesz mean inequalities of Harrell and Hermi](https://doi.org/10.1016/j.jfa.2008.02.016). We include the proof to specify the boundary assumptions.

Choose real orthonormal Dirichlet eigenfunctions $u_i$. For a fixed coordinate $x$ write $a_{ij}=\langle xu_i,u_j\rangle$. Since $xu_i\in H^1_0(\Omega)$ with $(-\Delta-\lambda_i)xu_i=-2\partial_x u_i$ in $L^2$, the spectral expansion gives
$$
 \sum_j(\lambda_j-\lambda_i)a_{ij}^2=1,\qquad
 \sum_j(\lambda_j-\lambda_i)^2 a_{ij}^2=4\|\partial_x u_i\|^2 .
$$
The first identity is integration by parts against $xu_i$, using zero extension. Multiply the first by $(z-\lambda_i)^2$ and the second by $z-\lambda_i$, subtract the second from the first and sum over $\lambda_i<z$. On the left the terms are
$$
                (z-\lambda_i)(z-\lambda_j)(\lambda_j-\lambda_i)a_{ij}^2 .
$$
Those with $\lambda_j<z$ cancel pairwise and the others are nonpositive. Summing over coordinates yields
$$
        3R_2(z)\le4\sum_i\lambda_i(z-\lambda_i)_+
                        =2zR_2'(z)-4R_2(z).
$$
This proves the monotonicity.

For all $z$ we have $R_2(z)\ge5(z-1)_+^2$. At $z_0=7/3$ the ratio of this latter bound to $z^{7/2}$ is maximal. For $z\ge z_0$ use the additional information
$$
          R_2(z)\ge5\,\frac{16}{9}\left(1+\frac{3(z-z_0)}7\right)^{7/2}.
$$
For $y=z-z_0\ge0$, Taylor expansion through degree five with nonnegative remainder gives
$$
 \frac{R_2(z)}5-(z-1)^2\ \ge\
       \frac37 y^2+\frac{15}{49}y^3+b_4 y^4+b_5 y^5,
 \qquad b_4=\frac{16}9\frac{35}{128}\left(\frac37\right)^4,\qquad
 b_5=-\frac{16}9\frac7{256}\left(\frac37\right)^5 .
$$
The constant and linear terms cancel. Integrating the elementary identity
$$
         Z_\Omega(t)=\frac{t^3}{2}\int_0^\infty e^{-tz}R_2(z)\,dz
$$
with the basic bound up to $z_0$ and the improved bound thereafter gives
$$
 Z_\Omega(t)\ \ge\
     5\left[e^{-t}+e^{-7t/3}
       \left(\frac37+\frac{45}{49t}+\frac{12 b_4}{t^2}+\frac{60 b_5}{t^3}\right)
       \right] .                                                       \tag{3}
$$
We will take $t=17/8$. Keeping only the first five exponentials would miss the second term in (3), which is needed for the stated constant.

## 2. Comparison with a ball

By [Luttinger's heat trace inequality](https://doi.org/10.1063/1.1666363), $Z_\Omega(t)\le Z_B(t)$ for the open ball $B$ of equal volume. Here are details of a deterministic proof sufficient for arbitrary bounded open sets.

For $\tau>0$ let $K_{\tau,D}$ on $L^2(D)$ have kernel $(4\pi\tau)^{-3/2}\exp(-|x-y|^2/(4\tau))$. It is the free heat operator on zero extensions restricted back to $D$, and is compact, positive and contractive. For every integer $m\ge2$,
$$
             \operatorname{Tr} K_{\tau,\Omega}^m
                       \le\operatorname{Tr} K_{\tau,B}^m .            \tag{4}
$$
Indeed the trace is a cyclic integral of the $m$ positive Gaussian factors and one indicator of the set at each vertex. Center $B$ at zero. Reflect across a plane with the origin in the preferred half-space. On each reflected pair move a single occupied point to the preferred side and leave pairs with zero or two points unchanged. This does not decrease the integral. To check this, integrate the vertices on the preferred side and sum over the two choices of side at each vertex. Each edge weight is the opposite-side weight plus a nonnegative difference times the indicator that the two choices agree. Expand the product. In each term the selected edges require constant choices on each connected component. A component with any empty pair contributes zero. Otherwise it permits two choices if all pairs are full, and at most one if any pair is singly occupied. The move attains the respective maxima simultaneously.

Such moves suffice to approach the ball in measure. Suppose the current set $D$ and $B$ lie in a fixed ball of radius $L$ about zero, preserved by the moves. For the plane $x\cdot e=a$ integrate the gain of intersection with $B$ over unit $e$ and $0<a<L$. The gain counts outer points $y\in D\setminus B$ reflected into $B\setminus D$. Every pair of such $y$ and $x\in B\setminus D$ has a unique plane bisecting the segment perpendicularly with these parameters, up to null sets. In fact $e=(y-x)/|y-x|$ and $a=(|y|^2-|x|^2)/(2|y-x|)$. For fixed $y$ the change $x=y-2(y\cdot e-a)e$ gives $dx=2|y-x|^2\,da\,dS(e)$ on the side $y\cdot e>a$. Thus the integrated gain is at least $|D\setminus B|\,|B\setminus D|/(8L^2)$. Choosing at least half the average gain each time forces convergence in measure. The cyclic integral is continuous in this convergence by boundedness on the fixed ball. This gives (4).

Set $\tau=t/m$. For each normalized eigenfunction on $\Omega$, Fourier transformation of the zero extension and Jensen's inequality give $\langle u_i,K_{\tau,\Omega}u_i\rangle\ge e^{-\tau\lambda_i}$, since the mean of $|\xi|^2$ against its squared unitary Fourier transform is $\lambda_i$. Apply convexity of the $m$th power to the spectral decomposition of $K_{\tau,\Omega}$ and sum. Hence $Z_\Omega(t)\le \operatorname{Tr} K_{\tau,\Omega}^m$.

On the ball the right side of (4) tends to $Z_B(t)$ as $m$ tends to infinity through even integers. To check this, order the eigenvalues $\mu_j(\tau)$ of $K_{\tau,B}$ decreasingly. The forms of $(I-K_{\tau,B})/\tau$ have Fourier multipliers $(1-e^{-\tau|\xi|^2})/\tau$ on zero extensions. They increase as $\tau\downarrow0$ to the Dirichlet form, finite precisely for $H^1_0(B)$ since the ball is smooth. By min-max, $(1-\mu_j(\tau))/\tau$ increases to a limit at most $\lambda_j(B)$. For the reverse inequality take the first $j$ orthonormal eigenvectors along a sequence $\tau\downarrow0$. Their Fourier tails beyond any radius $M$ have squared norm at most $2\lambda_j(B)/M^2$ once $\tau M^2\le1$. On each fixed frequency ball the restricted Fourier transform from $B$ is compact by its square-integrable kernel. A subsequence therefore converges strongly in $L^2$ for all $j$ vectors. Testing their span first with any fixed positive parameter in the forms and then decreasing that parameter to zero shows that the limiting $j$-space has Dirichlet Rayleigh quotients bounded by the preceding limit. This proves convergence by min-max.

Thus $\mu_j(t/m)^m\to e^{-t\lambda_j(B)}$. For even $m\ge4$ the sum of the half-powers $\mu_j(t/m)^{m/2}$ is bounded by $|B|(4\pi t/2)^{-3/2}$ by dropping the intermediate restrictions in the Gaussian integral. This bounds the tail of the full powers after $J$ by the square of this constant divided by $J+1$. It proves trace convergence and the comparison. The same unrestricted Gaussian estimate gives $Z_B(a)\le |B|(4\pi a)^{-3/2}$ for every $a>0$.

## 3. Certified numerical comparison

Suppose $|\Omega|\le 2.24\,(4\pi^4/3)$. Enlarge the comparison ball to radius $\pi R$ with $R=1.30843$, since $R^3>2.24$. This increases its trace by scaling. For this larger ball the eigenvalues are $(x/(\pi R))^2$, where $x$ ranges over positive roots of the spherical Bessel function $j_l$, each counted $2l+1$ times. Indeed separation in spherical harmonics of degree $l$ on the unit ball gives the regular radial equation for $r j_l(xr)$ with potential $l(l+1)/r^2$ and zero values at both ends.

The [rational verification](check_five_eigenvalues.py) encloses all roots below 12. The first root increases with $l$ by the radial min-max principle. Consecutive positive roots for fixed $l$ are at distance at least $\pi$, by testing $-w''+l(l+1)w/r^2=w$ for $w=r j_l(r)$ between its zeros and using the one-dimensional Dirichlet inequality. The first root at $l=0$ is $\pi$. The program uses intervals of width $0.00002$, checking opposite signs at the two ends. It checks equal signs across the remaining intervals, subdividing them into lengths less than three. The simple roots cannot be missed. For $l=8$ the first root exceeds 12, so no further orders are needed. The sign computation uses the series for $(2l+1)!!\,j_l(x)/x^l$ beginning at one with successive factors $-x^2/[2i(2l+2i+1)]$, $i\ge1$. The alternating tail decreases by the truncation point for $0\le x\le12$.

The 15 root intervals account for 93 modes. For the rest use $a=t/10$ and
$$
       \sum_{x\ge12} e^{-t\lambda}
        \le e^{-(t-a)(12/(\pi R))^2}\frac{|B_{\pi R}|}{(4\pi a)^{3/2}},
$$
counting multiplicities. With rational upper bounds on $\pi$ from Machin's formula and alternating Taylor bounds on the exponentials, the program verifies at $t=17/8$
$$
     Z_{B_{\pi R}}(t)<0.62852300+0.00000558
                       <0.62877320< Z_\Omega(t).
$$
The last inequality follows from (3). This contradicts the comparison and proves (2), and hence (1). $\square$

**What worked.** The four independent fields require five eigenvalues below or at the measured frequency. Counting the rest of the spectrum by the differential inequality provides a strict numerical gain over retaining just these five terms. A direct attempt to project the lowest eigenfunction and derivatives of the four fields simultaneously lost most of the gain through their nonzero inner products.

**Limits.** This excludes all discrepancies below the stated volume threshold. Larger regions may satisfy the spectral inequality. In particular, the calculation does not establish that a possible isolated match would generate a smaller one.
