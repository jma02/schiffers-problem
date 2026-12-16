# Two waves at a simple pole, with arbitrary complex relative slope

Fix $k>0$ and two distinct incident directions in the plane, including the opposite pair. Let $D,D'$ be bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors. We use $X=x_1+ix_2$, $Y=x_1-ix_2$ as independent complex variables, with $p=k^2/4$. All complexified fields satisfy $U_{XY}=-pU$.

Consider two regular real analytic zero arcs that would follow from equality of the full complex patterns. For example, take an analytic arc of $\partial D$ and an arc of $\partial D'$ in the exterior of $D$ exposed to the unbounded common exterior. Use the total fields of $D$ and their physical conjugates, complexifying after conjugation. On an arc of an analytic Dirichlet wall use the analytic extension near that arc. The elementary continuation of an arc parametrized by $x_1+ix_2=\gamma(u)$, $u$ real, is the curve $(\gamma(u),\overline{\gamma(\bar u)})$.

Here is the access hypothesis. Both complexified curves continue to the following graphs over the same second coordinate near infinity.
$$
 \begin{aligned}
       &X=a+t,\qquad X=a+t h(t),\qquad
         Y=Y(t)=B/t+C+O(t),\\
       &B\ne0,\qquad h(0)=\lambda,\qquad h\not\equiv1 .            \tag{1}
 \end{aligned}
$$
The remainder in $Y$ and the function $h$ are holomorphic at zero. Require also that the field germs can be continued from the physical exterior to a disk $|X-a|<d$ over a small nonzero initial $t$, with both zero identities on that **same determination**. In particular the same path of field germs from a physical exterior point must work for the fields and their conjugates. The disk contains the two zeros in its interior and is available with the zeros inside on a sufficiently small punctured parameter disk, allowing continued determinations. In fact the equation below gives continuation around every turn once the first zero is available and the tracks remain in the disk. Section 5 gives an example of access. The point $a$ itself need not belong to the physical exterior.

**Theorem.** Under this access hypothesis the two distinct obstacles cannot have equal patterns at both incident directions. For $\lambda\notin(0,\infty)$ or $\lambda=1$ even one incident wave distinguishes them. For a single match at a positive slope different from one it is necessary that $B$ and $\lambda B$ both be positive real numbers and that
$$
               J_n(k\sqrt B)=J_n(k\sqrt{\lambda B})=0              \tag{2}
$$
for some integer $n\ge1$.

The issue beyond the [earlier two-arc argument](two-local-arcs-and-two-waves.md) is $|\lambda|=1$ with $\lambda\ne1$. Rotating the Taylor series and evaluating the second zero then gives no strict contraction. We analyze large Taylor orders by subtracting an exactly separable equation. To rule out opposite waves we count changes of the fields along a separate physical circuit using [the measured-pattern theorem](four-measured-patterns-and-entire-fields.md).

## 1. Evolution on a disk and large Taylor orders

The tangent case $\lambda=1$ is excluded by [Theorem 1 on tangent curves](tangent-zero-curves-at-infinity.md), since $tY(t)$ stays bounded. Assume $\lambda\ne1$. Consider the complex span $\mathcal V$ of the continued solution germs and all their positive and negative turns in $t$ around zero. Let $M$ be one positive turn. Locally the equation for $U_X$ at fixed $X$ is
$$
       \partial_t U_X(X,Y(t))=-p Y'(t)\int_{a+t}^X U_X(S,Y(t))\,dS .
$$
On any slightly smaller fixed disk containing the two tracks, this bounded integral equation gives reversible continuation along compact parameter paths off zero. The primitive vanishing at $a+t$ recovers $U$, and the other zero persists. This proves the assertion about turns.

We prove $\dim\mathcal V<\infty$. For $|\lambda|\ne1$, temporarily interchange the two graphs if $|\lambda|>1$, changing parameter regularly and leaving the local turn unchanged up to conjugacy. Then the new relative slope has modulus below one and [Section 3 of the two-arc argument](two-local-arcs-and-two-waves.md) proves finiteness on this disk. That local argument uses only the strict modulus bound. We now treat $|\lambda|=1$, $\lambda\ne1$.

On the positive ray put $F(t,z)=U_X(a+tz,Y(t))$, $D_0=z\partial_z$ and $Jf(z)=\int_1^z f(w)\,dw$. Use the Hilbert space of power series with norm squared $\sum_{j\ge0} R^{2j}|f_j|^2$ for a fixed $R>1$, taking $t_0>0$ sufficiently small. All fields are holomorphic past the scaled disk for $0<t\le t_0$. The primitive is compact. Indeed integration from zero is a weighted shift with weights $R/(j+1)$ tending to zero, and the change of base is rank one. We have
$$
        tF_t=(D_0+\gamma(t)J)F,\quad
        \gamma(t)=-pt^2Y'(t)=g+O(t^2),\quad g=pB\ne0,\quad
        (JF)(h(t))=0.                                             \tag{3}
$$
One special family must be separated out. Let $\gamma_2$ be the coefficient of $t^2$ in $\gamma$ and compare (3) with $\gamma_*(t)=g+\gamma_2 t^2$, $h_*(t)=\lambda$. These model coefficients cannot both agree identically with the actual ones. Indeed that would give $Y(t)=B/t+C+c t$ for a constant $c$. The first real arc would then have Schwarz function $S(X)=B/(X-a)+C+c(X-a)$, since this rational equation continues back along the curve. On the real arc $S(X)=\bar X$, so $S^\#\circ S$ is the identity as a rational function, where $S^\#(z)=\overline{S(\bar z)}$. This requires degree one, hence $c=0$. The two curves would now satisfy $(X-a)(Y-C)=B$ and $(X-a)(Y-C)=\lambda B$ identically. On $Y=\bar X$ this product can be constant on an arc only if $C=\bar a$ and the constant is positive. Otherwise its imaginary part fixes a line, on which its real part is quadratic with nonzero leading coefficient, or the zero set consists of at most one point. The two constants cannot have positive real ratio here.

Suppose $\mathcal V$ is infinite dimensional. Then for every large $L$ there is a nonzero member with
$$
                 \|F(t)\|=O(t^L),\qquad
                 \|F(t)\|\ge c\,t^{L'}                            \tag{4}
$$
for some finite $L'$ and $c>0$ depending on the member. Here and below a zero slice would force a zero germ by the integral equation.

To prove (4), write $s=\log(t_0/t)$, $u=F/\|F\|$,
$q=\langle D_0u,u\rangle$ and $V=\|(D_0-q)u\|$. As in [the Taylor order calculation](tangent-zero-curves-at-infinity.md),
$$
 \frac{dq}{ds}\le -2V^2+2V\|\gamma J u\|,
 \qquad \left|\frac{d}{ds}\log\|F\|+q\right|\le C_0,
                 \qquad C_0=\sup|\gamma|\|J\| .                   \tag{5}
$$
At all sufficiently high half-integer values of $q$ the first derivative is strictly negative. Indeed $V\ge1/2$. Split at a fixed large Taylor degree $N$ so that $\|\gamma J\|$ restricted to the high tail is less than $1/8$, by compactness. The norm of the first $N+1$ coordinates of $u$ is at most $V/(q-N)$ for $q>N$. Thus $\|\gamma Ju\|\le1/8+C_0 V/(q-N)<V$ for $q$ sufficiently large. In particular each solution has $q$ bounded above for all $s\ge0$, giving the lower bound in (4).

Take a half-integer $m+1/2>L+C_0$ above this threshold. Fix a subspace of $m+2$ independent members. For each integer $S>0$ choose a member with Taylor coordinates $0,\ldots,m$ zero at $s=S$ and normalize at $s=0$. It has $q(S)\ge m+1$, so $q(s)>m+1/2$ for $0\le s\le S$ by (5). Pass to a subsequence in the fixed finite-dimensional unit sphere at $s=0$. The nonzero limit satisfies $q(s)\ge m+1/2$ for every $s$, and (5) proves the upper bound in (4).

## 2. Extracting a finite list of coefficients

Let $r\ge1$ be the first order of a nonzero difference in $\gamma-\gamma_*$ or $h-\lambda$. Put $T=D_0+gJ$ on the domain of $D_0$ in the Hilbert space above. Write $\gamma(t)=g+\sum_{l\ge1}\gamma_l t^l$ and use the bounded functionals
$$
          \sum_{l\ge0}t^l B_l f=(Jf)(h(t)).
$$
These are analytic in $t$ in operator norm since $h(0)$ lies inside the disk. Thus $B_0 f=(Jf)(\lambda)$, $B_l=0$ for $0<l<r$ and $B_r f=h_r f(\lambda)$, with $h_r$ the order $r$ coefficient of $h$.

We claim that (4) for arbitrarily large $L$ gives numbers $\nu$ of arbitrarily large real part and vectors $\phi_0\ne0,\phi_1,\ldots,\phi_r$ such that
$$
 \begin{aligned}
   (\nu+j-T)\phi_j&=\sum_{l=1}^{j}\gamma_l J\phi_{j-l},\\
   0&=\sum_{l=0}^{j}B_l\phi_{j-l}
                            \qquad(0\le j\le r).                   \tag{6}
 \end{aligned}
$$
Here $\nu$ is an eigenvalue of $T$. We use invertibility at $\nu+1,\ldots,\nu+r$ for large such eigenvalues, verified in Section 3. We give details to avoid assuming a power expansion of a possibly multivalued solution.

The resolvent $(w-T)^{-1}$ is meromorphic with finite order poles, finitely many in each bounded region. To see this directly, on any fixed disk of $w$ take a sufficiently high Taylor cutoff. The high-to-high block is invertible by a Neumann series using the diagonal part. Eliminating that block leaves a finite analytic matrix. Its determinant is not identically zero on the disk if the disk is enlarged first to contain a point with sufficiently negative real part, where the full inverse exists. This proves the assertion. For $|\Im w|>2\|gJ\|$ the inverse has norm at most $2/|\Im w|$ by the diagonal resolvent. These arguments also give bounded inverses into the domain equipped with the graph norm wherever the inverse exists.

Define the Hilbert-valued integral
$$
       P(w)=\int_0^{t_0}t^{-w}F(t)\,\frac{dt}{t}
                               \qquad(\Re w<L).
$$
Integrating (3) gives
$$
     (w-T)P(w)=\sum_{l\ge1}\gamma_l J P(w-l)-t_0^{-w}F(t_0).        \tag{7}
$$
Integration by parts can first be done in each coordinate. The resulting identity shows that $D_0 P(w)$ belongs to the Hilbert space. The right side continues (7) successively across vertical strips of width one. Take $t_0$ smaller than the coefficient radii of convergence. The tails converge normally on compact sets since the integral for $P(w-l)$ at large $l$ gives a bound $C t_0^l$ on bounded real-part intervals. Thus $P$ is meromorphic with only finitely many poles on each bounded real-part interval, and it is $O(1/|\Im w|)$ at large imaginary parts there. For the last assertion start with the integral bound in the original half-plane and apply the resolvent estimate to (7), inducting in strips.

There must be at least one pole. Otherwise $P$ is entire and square integrable on every vertical line. With $u=-\log t$ let $f(u)=F(e^{-u})$ for $u\ge-\log t_0$ and zero below. On $\Re w=c<L$, $P(c+i\xi)$ is the Fourier transform with positive sign of $e^{cu}f(u)$. The same identification holds in $L^2$ on every real level $c$ if there is no pole. Indeed pair the inversion formula with a smooth compactly supported test in $u$ after removing $e^{cu}$. The test contributes the entire factor $\int e^{-wu}\chi(u)\,du$, rapidly decreasing in imaginary directions on bounded strips by integration by parts. We can shift the integration line freely by Cauchy's theorem. This proves the identification in distributions, coordinate by coordinate, hence in the Hilbert space by Plancherel. Taking $c>L'$ now contradicts the lower bound in (4).

Choose a pole $\nu$ of smallest real part and write $\phi_0$ for its leading Laurent coefficient, of pole order $d$. In (7) the right side is regular there, so $(\nu-T)\phi_0=0$. Also $\Re\nu\ge L$. At each successive point $\nu+j$ through $j=r$ the right side has pole order at most $d$ by induction, since higher shifts lead strictly left of $\nu$. Invertibility there gives the same bound for $P$. Let $\phi_j$ be the coefficient of $(w-\nu-j)^{-d}$ there, allowing zero. The second identity in (3) gives the meromorphic equation $\sum_{l\ge0} B_l P(w-l)=0$. Comparing terms of order $-d$ in these two equations proves (6).

## 3. An exactly separable comparison and the first discrepancy

Put $L_0=J\phi_0$. The two equations at $j=0$ give
$$
          z L_0''-\nu L_0'+g L_0=0,\qquad
                            L_0(1)=L_0(\lambda)=0 .                \tag{8}
$$
Both zeros are simple by uniqueness at nonzero points. A sufficiently large eigenvalue of $T$ cannot be a positive integer $n$. Indeed the coefficients $c_j$ of an analytic solution in (8) satisfy
$$
                 (j+1)(j-\nu)c_{j+1}=-g c_j .
$$
At $\nu=n$ the coefficients through $n$ vanish and all higher ones are determined by $c_{n+1}$. At $z=1$ the sum beyond order $n+1$ has modulus at most $|c_{n+1}|(\exp(|g|/(n+2))-1)$, impossible for large $n$. For noninteger $\nu$ the recurrence determines an entire solution from its constant term. The same holds for all its positive integer shifts.

Define $L_j$ successively by
$$
        g L_{j+1}=(\nu+j+1)L_j-zL_j'.
$$
Differentiation and (8) give $L_{j+1}'=L_j$ and $zL_{j+1}''-(\nu+j+1)L_{j+1}'+gL_{j+1}=0$ by induction. At an endpoint $z=1,\lambda$ we have
$$
 \begin{aligned}
    L_1(z)&=-z\phi_0(z)/g,\qquad L_j(z)=D_j(z)L_1(z)\quad(j\ge1),\\
    D_1(z)&=1,\quad D_2(z)=(\nu+2)/g,\quad
    D_j(z)=\big((\nu+j)D_{j-1}(z)-zD_{j-2}(z)\big)/g\quad(j\ge3).
 \end{aligned}                                                       \tag{9}
$$
For fixed $j$, $D_j(1)$ is a polynomial in $\nu$ of degree $j-1$ with leading coefficient $g^{1-j}$. Thus $L_j(1)\ne0$ for all sufficiently large $\Re\nu$ and $1\le j\le r$. An eigenvector at $\nu+j$ would have a primitive vanishing at 1 proportional to $L_j$ by analytic uniqueness at zero. This proves the invertibility needed in Section 2 by the same finite matrix elimination.

To see why the coefficient $\gamma_2$ must be retained, use the equation for the field before taking the $X$ derivative. In coordinates $x=X-a,t$ the model is
$$
                       U_{xt}=(g/t^2+\gamma_2)U .
$$
It has the exact solution on a choice of logarithm
$$
        U_*(x,t)=t^{\nu+1}L_0(x/t) A(xt),\qquad
           y A''+(\nu+2)A'=\gamma_2 A,\quad A(0)=1 .                \tag{10}
$$
Here $A$ is the entire solution given recursively by the power series. Substitution cancels the mixed products of the two first derivatives and leaves (8) and the displayed equation for $A$. Thus both model zeros hold exactly. The powers after removing $t^\nu$ from $\partial_x U_*(tz,t)$ have coefficients $\phi_j^*$, starting at $\phi_0$, satisfying (6) for the model. Indeed the factor remaining after differentiation is $\partial_z(L_0(z)A(t^2z))$. Invertibility at the first $r-1$ shifts gives $\phi_j=\phi_j^*$ there.

Let $\delta$ be the coefficient of $t^r$ in $\gamma-\gamma_*$ and put $P=J(\phi_r-\phi_r^*)$. Subtract the two equations at order $r$ to obtain
$$
     zP''-(\nu+r)P'+gP=-\delta L_0,\qquad
                P(1)=0,\qquad P(\lambda)+h_r\phi_0(\lambda)=0.      \tag{11}
$$
For $r=1,2$ we have $\delta=0$, so $P=0$ by invertibility. Then $h_r=0$ as well, contrary to the definition of $r$. For $r\ge3$, the left operator in (11) takes $L_1$ to $(1-r)L_0$. Its analytic kernel is spanned by $L_r$. Hence
$$
         P=\frac{\delta}{r-1}\left(L_1-\frac{L_r}{D_r(1)}\right).
$$
Use the second endpoint and divide by $\phi_0(\lambda)\ne0$ to get
$$
             h_r=\frac{\delta\lambda}{g(r-1)}
                     \left(1-\frac{D_r(\lambda)}{D_r(1)}\right).    \tag{12}
$$
The ratio tends to one as $\Re\nu\to+\infty$, so $h_r=0$. But the polynomial $D_r(\lambda)-D_r(1)$ has degree $r-3$ and leading coefficient
$$
                            -(r-2)(\lambda-1)g^{2-r}.
$$
This follows from (9), starting at $r=3$, by taking the difference at the two endpoints. It is nonzero and cannot vanish for arbitrarily large $\nu$. Thus $\delta=0$ too. This contradiction proves finite dimensionality.

## 4. Counting directions using two different circuits

We return to any slope other than 1 with $\mathcal V$ now finite dimensional. The dimension of the quotient $\mathcal V/(M-I)\mathcal V$ equals that of $\ker(M-I)$. We bound it in two ways.

**Bound from the two zeros.** Each nonzero invariant solution is single-valued on the punctured $t$-disk. In scaled coordinates its growth is at most a power of $1/|t|$, uniformly on one full turn on every fixed bounded $z$ disk. Indeed use (3) on any larger disk containing $1,\lambda$ in its interior. The radial evolution towards zero has diagonal part $-D_0$ and a uniformly bounded perturbation, giving the upper growth bound by the norm derivative. Initial norms are bounded around a sufficiently small starting circle. The field itself is $t JF$. Thus its Laurent series in $t$ starts with $t^{-j}L(z)$ for an integer $j$. Substitution in the equation and zero traces gives
$$
       z L''+(j+1)L'+pB L=0,\qquad L(1)=L(\lambda)=0.
$$
For each $j$ the analytic solution at zero is unique up to scale by coefficient recursion, proportional to $z^{-j/2}J_{|j|}(k\sqrt{Bz})$ in power series notation. The zero at 1 implies $B>0$. In fact for $f(x)=J_{|j|}(k\sqrt B\,x)$ with $f(1)=0$, the radial equation gives
$$
   k^2 B\int_0^1 x|f|^2\,dx
     =\int_0^1 (x|f'|^2+j^2|f|^2/x)\,dx>0.
$$
The same calculation yields $\lambda B>0$ if $\lambda\ne0$. Distinct nonnegative integer orders have no common nonzero Bessel zero, by [Bourget's hypothesis, DLMF §10.21(i)](https://dlmf.nist.gov/10.21.i). Thus all possible leading terms have the same $|j|$, and canceling leading coefficients gives dimension at most two. At $\lambda=0$ the profile for $j\ge0$ is nonzero at zero, leaving at most one dimension. For two dimensions both signs of a nonzero index must occur, giving (2).

**Bound from the physical fields.** Any member of $(M-I)\mathcal V$ has horizontal trace at the initial parameter extending to an entire function of $X$ bounded by $C_1\exp(C_1\sqrt{1+|X|})$. To see this write the equation along the circuit as
$$
       U_t(X,t)=-pY'(t)\int_a^X U(S,t)\,dS+U_t(a,t),
$$
using $U(X,t)$ here for the pulled-back function. The primitive at $a$ is independent of $t$. As $Y$ returns, the evolution of the initial data contributes no change. The increment is the integral of the scalar forcing $U_t(a,t)$ times
$$
       \sum_{l\ge0}\frac{[-p(Y_{\rm end}-Y(t))(X-a)]^l}{(l!)^2},
$$
giving precisely the bound.

If the continuation of a linear combination of the **original** field germs belongs to this image, transport its entire horizontal trace back along the original access. On each small product chart use a base point in its horizontal disk and the same constant-base formula with the scalar forcing supplied by the known germ there. Each $l$-fold primitive on an entire input is bounded by the maximum on the straight segment times $|X-X_{\rm base}|^l/l!$. The other factorial from the exponential preserves the square-root exponential bound. A finite chain of charts reaches the physical starting point and yields the same conclusion for every nearby fixed $Y$. This uses continuation back only for the combination of original germs. No return path for an arbitrary extra branch is assumed.

For one plane wave and its physical conjugate the incident traces contain two exponentials in $X$ with opposite nonzero exponents. At fixed physical exterior $Y$, the layer terms grow at most like $C_1\exp(C_1\sqrt{1+|X|})$ along each chosen terminal ray after a compact path through the exterior. Indeed for a source $\xi\in\partial D$ the squared argument without the factor $k^2$ is $(X-\xi)(Y-\bar\xi)$, linear in $X$. Use the logarithm and Bessel series of the Green function as in [Section 2 of the circular crossing proof](one-wave-at-every-circular-crossing.md). The compact prefix stays a positive distance from the sources and the logarithm adds at most logarithmic growth along each ray. Choosing the two rays of maximal incident growth proves independence of the two classes modulo $(M-I)\mathcal V$. This supplies the lower bound two for a single match.

For two waves consider a positive circuit of $X$ alone around **all** the material of $D$, starting at a physical exterior point and keeping $Y$ near its initial value. Any combination of original germs in $(M-I)\mathcal V$ has zero change on this circuit by the entire horizontal trace. We compute the rank of the change on the original four germs. For an outgoing physical layer of density $\sigma=-\partial_\nu U$ on $\partial D$, let
$$
                   f(\theta)=\int_{\partial D}
                              e^{-ik\theta\cdot y}\sigma(y)\,dS_y .
$$
This is the physical far field up to one nonzero constant. The logarithmic part of the outgoing fundamental solution is
$-(4\pi)^{-1}J_0(k\sqrt Q)\log Q$, $Q=(X-\xi)(Y-\bar\xi)$, with the remaining part entire in $Q$. The incoming kernel has **the same** logarithmic part. The circuit therefore adds to the field on the physical slice
$$
        -\frac i2\int_{\partial D}J_0(k|x-y|)\sigma(y)\,dS_y
              =-\frac{i}{4\pi}\int_{S^1} e^{ik\theta\cdot x}
                                              f(\theta)\,dS(\theta).
$$
For the physical conjugate replace $\sigma$ by $\bar\sigma$, so $f(\theta)$ is replaced by $\overline{f(-\theta)}$. This is [the Green function circuit calculation](one-wave-at-a-simple-pole.md) applied separately to both kernels. The incident terms are unchanged. By Fourier uniqueness and analytic continuation the rank of these four changes equals the dimension of the span of the two measured patterns and their reflected conjugates. By [Theorem 1 of the measured-pattern test](four-measured-patterns-and-entire-fields.md) that dimension is at least three, including for opposite waves. Consequently the four original classes in $\mathcal V/(M-I)\mathcal V$ span at least three dimensions, contradicting the upper bound two. This proves the theorem.

## 5. Nested arcs with a nonreal slope of modulus one

Use the strictly nested family in [Section 4 of the tangent example](tangent-zero-curves-at-infinity.md) with the following modification. Fix $0<r<1$ and set
$$
 \begin{aligned}
    c&=(r+1/r)/2,\quad P(z)=(z+r)(z+1/r)(z+c),\\
    L(z)&=(z+r)^2(z+1/r)^2,\quad
    Q(z)=P(z)-P(-1)L(z)/L(-1),\\
    G(z)&=z+\delta P(z)+i\epsilon Q(z),\qquad F(w)=w+\eta/(w+r).
 \end{aligned}                                                       \tag{13}
$$
First take sufficiently small real $\delta>0$ and $\eta\ne0$, then sufficiently small real $\epsilon\ne0$. The two walls are the images of the unit circle by $F$ and $F\circ G$. One can use only their short arcs near the input $-1$. The conclusion for these arcs remains valid under changes away from them that preserve the access.

At $\epsilon=0$, strict nesting and regularity follow from the divided difference estimates in the linked example. In particular $G$ is univalent near the disk of radius $1/r$, maps the unit circle outside the closed unit disk and its bounded image contains that disk. These strict conditions persist for small $\epsilon$, as does strict convexity of both walls by $C^2$ convergence for small parameters. Put $v_o=G(-1)<-1$, real since $Q(-1)=0$, and take
$$
       Y(v)=F(v),\qquad q_i(v)=F(1/v),\qquad
       q_o(G^\#(z))=F(G(1/z)).
$$
These are the two reflection equations, since $F$ has real coefficients. The first track starts at $v=-1$ and the second at $v=v_o$. At $v_*=-r$ both reach $a=F(-1/r)$, since $G,G^\#$ fix $-r,-1/r$. The branch of the inverse of $G^\#$ persists over $[v_o,-r]$ by univalence and compactness. With $t=q_i(v)-a$ one gets (1) with $B=-\eta F'(-1/r)/r^2$. Both $P'$ and $Q'$ take the same positive value $d=(1/r-r)^2/2$ at the two fixed points. Therefore
$$
         \lambda=\frac{q_o'(-r)}{q_i'(-r)}
                  =\frac{1+(\delta+i\epsilon)d}
                         {1+(\delta-i\epsilon)d}.
$$
This is nonreal of modulus one. In particular even one incident direction distinguishes the obstacles.

For the access, at $\epsilon=0$ use the free real segment $[a,F(-1))$. The track $q_o([v_o,-r])$ stays in the compact subsegment $[a,F(v_o)]$ a positive distance from the smaller material. For small $\epsilon$ it stays in an arbitrarily thin complex neighborhood of this subsegment, while $q_i$ and $Y$ are unchanged. On $[v_o,-1]$ use the product continuation of the fields over the real segment, with the analytic Dirichlet germ at $F(-1)$ as in [Section 2 here](two-local-arcs-and-two-waves.md). The same product germ includes the displaced outer track since the smaller obstacle is fixed. From $-1$ to $-r$ the bounded primitive equation of Section 1 propagates the fields over a fixed thin convex neighborhood of $[a,F(-1)]$ with zero at $q_i$. Thus the outer identity persists on precisely the determination used for the inner one. This verifies access also for the physical conjugates.

**What worked.** The order-two correction to the large-order calculation cancels exactly. Equation (10) explains the cancellation. After subtracting that model, the first coefficient that actually differs gives a polynomial test at arbitrarily large orders. A separate circuit of the physical sources gives three independent changes even for opposite waves.

**Where this stops.** These are conditions on continued wall equations. No argument here forces arbitrary walls to reach the same simple pole on compatible determinations. A different singularity or the absence of any common continuation needs a separate argument.

[Checks](check_arbitrary_pole_slopes.py) test the endpoint recurrence, separation in (10), the missing order-two term and the slope formula.
