# Two prescribed directions at a square-root branch of arbitrary order

Let $D,D'$ be bounded planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Fix $k>0$. Suppose a match of their full complex far-field patterns would give two regular real analytic zero arcs for each of the measured total fields of $D$, one on its boundary and the other on that of $D'$. For instance take a piece of the wall of $D$ and an exposed piece of the other wall in the exterior of $D$. Write $X=x_1+ix_2$, $Y=x_1-ix_2$ as independent complex variables, $p=k^2/4$. Use the [access hypothesis for a simple pole](two-waves-at-arbitrary-simple-pole-slopes.md) with the following change of parameter. For an integer $d\ge1$ take
$$
 \begin{aligned}
       t&=\tau^d,\qquad Y=\frac B t\left(1+\sum_{l\ge1} b_l\tau^l\right),
                 \qquad B\ne0,\\
       X_i&=a+t,\qquad X_o=a+t h(\tau),\qquad
                          h(0)=\lambda,\quad h\not\equiv1 .         \tag{1}
 \end{aligned}
$$
The series converges and $h$ is holomorphic near zero. The two complex curves must continue the actual real arcs. Require a common continuation of the physical fields and their physical conjugates from an exterior germ, with both zero identities on the same determination on a fixed horizontal disk about $a$ over small nonzero $\tau$. Turns about zero are allowed to change the determination. The point $a$ need not be in the physical exterior.

**Theorem.** If $d=2$, no two distinct prescribed incident directions can give a match. This includes opposite directions, every complex $\lambda$, and a first noninteger power arbitrarily far out in either expansion. In fact for any $m$ distinct directions and any $d$, a match requires at least $2m$ different indices $j\in\frac1d\mathbb Z$ for which the equation
$$
      zL''+(j+1)L'+pB L=0,\qquad L(1)=L(\lambda)=0                 \tag{2}
$$
has a nonzero solution analytic at zero. For $\lambda=1$ even one match is impossible by [the tangent curve theorem](tangent-zero-curves-at-infinity.md).

The count in (2) refers to signed orders. Negative **noninteger** orders cannot be replaced by their absolute values. There is no assumption here about common zeros for orders whose difference is nonintegral.

## 1. Independence from a single continued arc

For a physical obstacle with even one wall arc as in (1), let $F_j$ denote the complex pattern for incident direction $u_j$, and let $\mathcal J F(\theta)=\overline{F(-\theta)}$. Then
$$
        \dim_{\mathbb C}\operatorname{span}\{F_j,\mathcal J F_j:
                                      1\le j\le m\}=2m.            \tag{3}
$$
It suffices that on the continued arc $X$ stays bounded while $Y$ takes arbitrarily large values along every ray. The pole of $Y$ in $\tau$ ensures this by local inversion, using a holomorphic $d$th root of the nonvanishing factor in $1/Y$.

Indeed no nonzero finite plane wave sum plus an angular integral with an integrable density can vanish on the arc, provided the sum has at least one nonzero coefficient after grouping equal directions. Identify a unit vector $u$ with $u_1+iu_2$. The plane wave is
$$
          e_u=\exp\!\left(\frac{ik}2(\bar u X+uY)\right).
$$
Its restriction, and that of the angular integral, continues along the complex curve. Choose one nonzero coefficient at $u$, take $Y=-is\bar u$, $s\to+\infty$, and divide the identity by $e_u$. The factors involving $X$ in every quotient stay uniformly bounded. The modulus from $Y$ for a different direction $v$ is $\exp(ks(\Re(v\bar u)-1)/2)\to0$. The integral tends to zero by dominated convergence. Only the chosen nonzero coefficient remains, a contradiction.

For detail on passing to patterns, first the $F_j$ are independent by Rellich's lemma and the preceding argument with zero integral. If (3) fails, their span intersects its reflection in a nonzero space invariant under $\mathcal J$. Taking the fixed real or imaginary part there gives a nonzero $v=\mathcal J v=c_k\sum_j A_jF_j$, where $c_k$ is the normalization in [Section 1 of the measured-pattern theorem](four-measured-patterns-and-entire-fields.md). The proof of (3)–(4) there uses only linearity and the outgoing and incoming coefficients, hence applies to $P=\sum_j A_j e_{u_j}$ with any finite number of terms. Thus
$$
            P+\overline P+\int_{S^1} e_\theta v(\theta)\,dS(\theta)
$$
vanishes on the physical wall, with the bar taken before complexification. Its finite sum cannot be zero. Otherwise the integral alone vanishes on the whole boundary and the far-field operator annihilates $v$. By normality so does its adjoint. Pairing that continuous adjoint output with the atomic input $\sum_j A_j\delta_{u_j}$ gives $\|v\|_2^2=0$ since $v$ is the corresponding output times a nonzero constant. This is exactly the normality argument in the linked proof. The single-arc calculation now proves (3).

## 2. A finite-dimensional space of continued fields

Let $\mathcal V$ be the complex span of all the physical total fields and their conjugates continued to the disk in (1), together with all their turns in $\tau$. Denote one positive turn by $M$. We show that $\mathcal V$ is finite dimensional for every $d$.

Suppose $\lambda\ne1$. If $|\lambda|>1$, exchange the graphs, using $\tau'=\tau h(\tau)^{1/d}$ with a local holomorphic root. Hence assume $|\lambda|\le1$. We use the proof of [Sections 1–3 of the simple-pole theorem](two-waves-at-arbitrary-simple-pole-slopes.md), giving the changes for nonintegral powers below. For $t>0$ take $\tau=t^{1/d}$, define
$$
 \begin{aligned}
    F(t,z)&=U_X(a+tz,Y),\quad D_0=z\partial_z,\quad Jf(z)=\int_1^z f(w)\,dw,\\
    tF_t&=(D_0+\gamma J)F,\qquad (JF)(h(\tau))=0,\qquad
    \gamma=-\frac p d\tau^{d+1}Y_\tau,\quad g=\gamma(0)=pB .
 \end{aligned}                                                     \tag{4}
$$
This follows from $U_{XY}=-pU$ and $U=tJF$. The bounded primitive equation at fixed $X$ gives continuation around a turn in $\tau$ exactly as in the linked proof. The Hilbert space has squared norm $\sum_{l\ge0}R^{2l}|f_l|^2$ for Taylor coefficients in $z$ and any fixed $R>1$.

Suppose the dimension is infinite. The Taylor order estimate (5) there uses only boundedness of $\gamma$ and compactness of $J$. Thus for arbitrarily large $L$ there is a nonzero solution with $ct^{L'}\le\|F(t)\|\le Ct^L$ for some finite $L'$. Applying the Mellin integral (7) there with shifts $l/d$ gives an eigenvalue $\nu$ of $T=D_0+gJ$ with $\Re\nu\ge L$ and an eigenvector $\phi$ satisfying $(J\phi)(\lambda)=0$. More precisely the same coefficient equations (6) there hold through any fixed number of steps, with orders $0,1/d,2/d,\ldots$ in place of the integers. Indeed the integral of each coefficient times $t^{l/d}$ shifts the argument by $l/d$, normal convergence follows from the convergent series in $\tau$, and the strips of continuation now have width $1/d$. The vertical bounds, exclusion of an entire transform by the lower bound, and extraction of the highest Laurent coefficient at a leftmost pole are unchanged. This extraction requires invertibility of $\nu+s-T$ for each of the finitely many positive shifts $s$ used below.

For large $\Re\nu$ this invertibility at fixed positive integer shifts follows from (8)–(9) in the linked proof, using only the endpoint 1. For any sequence of eigenvalues of $T$ with real parts tending to infinity, the distance to the nonnegative integers tends to zero. In fact unit eigenvectors tend weakly to zero since the eigenvector equation forces each fixed Taylor coordinate to tend to zero. Compactness then gives $\|(D_0-\nu)\phi\|=o(1)$ for unit vectors. This proves the distance assertion by diagonality. In particular each fixed positive noninteger shift is also invertible for sufficiently large $\Re\nu$, by the finite-dimensional elimination in Section 2 there.

Here is the estimate that handles all the noninteger corrections. Put $\nu=n+\epsilon$ with $n$ the nearest integer and $\epsilon=o(1)$. For large $n$, $\epsilon\ne0$ by the coefficient argument in (8) of the simple-pole proof. Normalize the Taylor coefficient $\phi_n=1$, possible since
$$
    \nu\phi_0=-g\sum_{l\ge0}\frac{\phi_l}{l+1},\qquad
            \phi_l=\frac{g\phi_{l-1}}{l(\nu-l)}\quad(l\ge1).        \tag{5}
$$
For $l\ne n$ the successive ratios are $O(1/n)$ uniformly, since $l|\nu-l|\ge c n$. The sum in (5) is therefore $\phi_0(1+O(1/n))+1/(n+1)+O(n^{-2})$, and
$$
 \phi_0=-g/n^2+O(n^{-3}),\qquad
       \epsilon=\frac{g^n\phi_0}{n!\prod_{l=1}^{n-1}(l+\epsilon)} .
$$
In particular $\epsilon$ decays faster than every negative power of $n$. The zero $(J\phi)(\lambda)=0$ implies
$$
        \lambda^{n+1}=1+O(n^{-1}),\qquad
        \phi(\lambda)=\lambda^n+O(n^{-1}),\qquad
        \phi(1)=1+O(n^{-1}).                                      \tag{6}
$$
Indeed the contribution of all but index $n$ to the primitive on $|z|\le1$ is $O(n^{-2})$. This already contradicts $|\lambda|<1$.

Let $|\lambda|=1$. As in the simple-pole proof compare $\gamma,h$ with $\gamma_*=g+\gamma_2 t^2,h_*=\lambda$, where $\gamma_2$ denotes the coefficient of $t^2$. There is a first order $r\in\frac1d\mathbb N$, $r>0$, where at least one differs. Otherwise $Y=B/t+C+c t$ and the rational Schwarz function of the first real arc must have degree one by composition with its conjugate, hence $c=0$. The real arcs would then force $B$ and $\lambda B$ both positive, excluded by $|\lambda|=1$, $\lambda\ne1$. The separated solution (10) there with $L_0=J\phi$ supplies comparison coefficients at all orders, with zero coefficients for noninteger orders. They agree with the extracted coefficients below $r$ by invertibility at each shift.

Write $\delta$ and $\eta$ for the coefficients of $t^r$ in $\gamma-\gamma_*$ and $h-\lambda$. For the difference $\psi$ of the actual and comparison coefficients of $F$ at order $r$ the two equations become
$$
          (\nu+r-T)\psi=\delta J\phi,\qquad
                   (J\psi)(\lambda)+\eta\phi(\lambda)=0.           \tag{7}
$$
At $r=1$ the derivative in (4) kills the constant term of $Y$, so $\delta=0$. At $r=2$ we also have $\delta=0$ by definition. In either case $\eta=0$ by (6)–(7), a contradiction. For $r\ne1,2$, put $Z_s=(\nu+s-T)^{-1}\mathbf 1$. Since $[T,J]f=Jf+f(1)\mathbf 1$,
$$
     J\phi=-\phi(1)Z_1,\qquad
     \psi=\frac{\delta\phi(1)}{r-1}(Z_r-Z_1).                      \tag{8}
$$
We claim
$$
           (J(Z_r-Z_1))(\lambda)
                     =\frac{(2-r)(\lambda-1)}{n^2}+O(n^{-3}).       \tag{9}
$$

To verify this, the Taylor coefficients of $Z_s$ satisfy (5) with $\nu+s$ in place of $\nu$ and an added 1 on the right of the first equation. If $s$ is nonintegral, every ratio is $O_s(1/n)$. For a positive integer $s$ the only exceptional step is at $n+s$. Direct cancellation against (5), with $\phi_n=1$, gives
$$
 \frac{(Z_s)_{n+s}}{(Z_s)_0}
     =\frac{g^s}{\phi_0}\frac{n!}{(n+s)!}
                     \frac{1}{\prod_{l=n}^{n+s-1}(l+\epsilon)}
     =O_s(n^{2-2s}).                                               \tag{10}
$$
The constant coefficient is nonzero by the recurrence and forcing. Even for $s=1$ the exceptional term contributes only $O(|(Z_s)_0|/n)$ to the sum in the first equation. Thus, for $s=1,r$,
$$
 \begin{aligned}
        (Z_s)_0&=1/n-(s+g)/n^2+O(n^{-3}),\\
        (Z_s)_1&=g/n^2+O(n^{-3}).
 \end{aligned}
$$
For $s=r$ all remaining coefficients have absolute sum $O(n^{-3})$, by the ratio bounds and (10) when needed. For $s=1$ the exceptional coefficient is $-1/n+O(n^{-2})$ by (8). Its successors have total modulus $O(n^{-2})$ and hence contribute only $O(n^{-3})$ to the primitive on the unit disk. The intervening indices $2,\ldots,n$ also contribute $O(n^{-3})$. The constant terms of $Z_r-Z_1$ therefore give $(1-r)(\lambda-1)/n^2$ to leading order after integration. The exceptional coefficient adds $(\lambda^{n+2}-1)/n^2=(\lambda-1)/n^2+O(n^{-3})$ by (6). This proves (9).

Since $|\phi(\lambda)|\to1$, equations (7)–(9) first force $\eta=0$ and then $\delta=0$. This contradicts the choice of $r$ and proves finite dimensionality. The argument also gives a second proof of the integer-order discrepancy calculation.

## 3. Counting the leading terms

We have
$$
           2m\le\dim\big(\mathcal V/(M-I)\mathcal V\big)=\dim\ker(M-I).       \tag{11}
$$
Indeed, by [the two-circuit argument, Section 4](two-waves-at-arbitrary-simple-pole-slopes.md), the change of any germ in a turn in $\tau$ has entire horizontal trace. The integration there uses only that $Y$ returns to its starting value. For a combination of original germs lying in this image, the entire trace transports back along the access path, so the change around the physical obstacle in $X$ at fixed $Y$ is zero. On the original germs the latter changes are the angular integrals of $F_j,\mathcal J F_j$, up to nonzero factors, by the logarithmic term of the two-dimensional Green function. They are independent by (3) and Fourier uniqueness. This proves the inequality.

Each nonzero invariant germ has a first Laurent term $t^{-j} L(z)$ for the field $U$ in scaled coordinates, with $j\in\frac1d\mathbb Z$. In fact the radial norm estimate for (4) on a fixed disk gives a power bound uniform on a full turn in $\tau$ since the diagonal part for decreasing $|t|$ is $-D_0$ and the rest is bounded. Use $U=tJF$ and the single-valued Laurent expansion in $\tau$. Substitution gives (2), whose solutions analytic at zero have dimension at most one for each signed $j$, by
$$
           (l+1)(l+j+1)L_{l+1}=-pB L_l .
$$
This remains true for negative integers where the first free coefficient is at $l=-j$. Eliminate equal leading terms in a basis of the finite-dimensional kernel to get distinct indices. If the graphs were exchanged above, return to the original coordinates first. The regular change of parameter gives the same invariant space, and the radial bound works on any fixed larger disk. This proves the general count.

For integer $j$ the analytic solution is proportional to $z^{-j/2}J_{|j|}(k\sqrt{Bz})$. At most two signed integers occur by the zero at 1 and [Bourget's theorem](https://dlmf.nist.gov/10.21.i). For $j\in\mathbb Z+1/2$ the analytic solution is proportional to $z^{-j/2}J_j(k\sqrt{Bz})$, interpreted by its power series. At most **one** such signed order occurs.

Indeed if $J_u(x)=J_{u+m'}(x)=0$ for $u\in\mathbb Z+1/2$, $m'$ a positive integer and $x\ne0$, then $J_{u+1}(x)\ne0$ by the [derivative identity and recurrence](https://dlmf.nist.gov/10.6.i) and uniqueness for the differential equation. At this zero, $J_{u+m'}(x)/J_{u+1}(x)$ is a polynomial in $1/x$ of degree $m'-1$ with leading coefficient $\prod_{l=1}^{m'-1}2(u+l)\ne0$. Thus $m'=1$ is impossible and otherwise $x$ is algebraic. But starting from the [explicit orders $-1/2,1/2$](https://dlmf.nist.gov/10.16.E1), the recurrence in either direction, after removing the common square-root factor, expresses $J_u(x)$ by a nonzero row acting on $(\cos x,\sin x)$. This row has algebraic entries since each recurrence matrix has determinant 1. A zero would therefore make $e^{2ix}$ algebraic by writing sine and cosine in exponentials. This contradicts [Lindemann's theorem](https://encyclopediaofmath.org/wiki/Lindemann_theorem).

For $d=2$ there are consequently at most three possible leading terms, contradicting (11) for $m\ge2$.

## 4. Consequence for other denominators and a nested example

If $h$ is analytic in $t$, $0<\lambda<1$, and the first noninteger exponent in $tY$ is $\alpha$, the proof of [the fractional coefficient bound](fractional-terms-at-a-simple-pole.md) under its access assumptions gives
$$
        2m\le l(l+1)/2,\qquad l=\max(0,\lfloor\alpha\rfloor-2).
$$
Indeed (11) replaces its lower bound (7) on the dimension of the same fixed space. Its upper bound does not use the incident directions. Thus for $\alpha<5$ opposite directions are covered as well. The square-root theorem above has no such upper limit on $\alpha$.

For actual nested walls modify [the local two-arc example](two-local-arcs-and-two-waves.md). Take any integer $N\ge5$, and small nonzero real $e,b$ with $e<0$. Set
$$
     G(z)=\frac9{32}+\frac{155}{96}z+\frac{z^2}{16},\qquad
     F(w)=w+\frac{e}{w+1/4}+b\left(1+\frac1{4w}\right)^{N+1/2}.
$$
Use the branch positive at infinity. The inner and outer walls are $F$ and $F\circ G$ of the unit circle. We have $G(\{|z|<1\})\supset\{|z|\le1\}$ by Rouché's theorem. The divided difference of $G$ is nonzero on a neighborhood of the closed disk. That of $F$ on $|w|\ge1$ is uniformly close to 1 by smallness and bounded derivatives of the perturbations as functions of $1/w$ on the unit disk. Thus the walls are regular, analytic and strictly nested.

On the input interval $[-61/48,-1/4)$ write
$$
       Y(v)=F(v),\qquad q_i(v)=F(1/v),\qquad
       q_o(G(z))=F(G(1/z)),\qquad -1\le z<-1/3 .
$$
The inner track is needed only from $v=-1$ onward. Both formulas on the appropriate tracks follow by reflection from the left arcs. As in the linked example the real interval from $a=F(-4)$ to $F(-1)$ is free of inner material except at its right endpoint, and the outer track runs from $F(-61/48)$ to $a$. The product continuation across the free segment and then the bounded primitive evolution based at $q_i(v)$ give the same determination on both tracks. This uses only regularity on compact subintervals before the endpoint. In particular it does not require $F(v)$ to remain bounded there as $v\to-1/4$.

Both tracks are regular at $v_*=-1/4$, with $t=q_i(v)-a$, $A=q_i'(v_*)=-16F'(-4)<0$. We have
$$
           B=eA>0,\qquad \lambda=\frac{9G'(-3)}{16G'(-1/3)}
                            =\frac{1071}{2416}.
$$
Since $1+1/(4v)$ has a simple zero at $v_*$, the first noninteger exponent in $tY$ is $N+3/2$. The earlier bound by itself no longer rules out two directions at these orders. The theorem applies for all $k>0$.

**What worked.** The rank calculation uses the separate variations of the measured fields and their conjugates, even when the incident directions are opposite. A single exceptional Taylor coefficient in (9) supplies a term of the same size as the low coefficients. Keeping it gives precisely the cancellation at order two.

**What remains.** Counting the integer and half-integer orders separately suffices for a square root. For general denominators this argument gives necessary conditions and does not exclude four different indices in (2). More importantly, an arbitrary pair of walls need not supply the common continuation (1).

[Exact checks](check_square_root_branch.py) cover the shifted coefficient ratios, the leading cancellation, half-integer recurrences and the geometry. They do not verify the analytic continuation assumptions for arbitrary walls.
