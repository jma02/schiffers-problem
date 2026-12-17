# A Fourier volume bound for two prescribed waves in three dimensions

**Theorem.** Let two distinct bounded sound-soft obstacles in $\mathbb R^3$ have $C^2$ boundaries and connected exteriors. Suppose their full complex far fields agree at $k>0$ for two different incident plane waves, including possibly opposite directions. Let $G$ be the unbounded common exterior. Every nonempty connected component $\Omega$ of either exterior minus $\overline G$ satisfies
$$
              |\Omega|>2.043\,\frac{4\pi}{3}\left(\frac{\pi}{k}\right)^3 .
                                                                  \tag{1}
$$
In particular this applies to each component between strictly nested walls. There is no condition on the number of connected components of material. The earlier [volume estimate](three-dimensional-volume-from-two-waves.md) has factor $2.035$.

The proof below applies to **any** bounded connected open set with a Dirichlet eigenvalue of multiplicity at least four in dimension three. We use Fourier projections and the identity for derivatives between eigenfunctions at the same eigenvalue. Related uses of commutators and Fourier projections in general eigenvalue estimates appear in [Blanchi, Sections 2–3](https://lucablanchi.it/ai-math/dirichlet-eigenvalues). We use no numerical bound or theorem from that discussion.

## 1. The matrix of directional energies

The two complex total fields of the owner of the exterior restrict to four independent real Dirichlet eigenfunctions on $\Omega$, from their real and imaginary parts. The boundary values follow from Rellich's lemma and continuity. Membership in $H^1_0$ follows by truncation away from the zero value. For independence, a real relation continues to the whole exterior. The real incident sum in that relation must decay and therefore vanish everywhere by averaging over a ray separating the distinct frequencies. The complex scattered combination is then purely imaginary and outgoing, so it is also incoming and vanishes. For opposite directions the remaining incident combination depends on just one coordinate. Its vanishing on the obstacle wall implies vanishing throughout the obstacle by following perpendicular lines to the wall, hence everywhere. This proves independence also in that case. See [the details here](two-prescribed-eigenspaces.md).

Use coordinates $kx$ and keep the notation $\Omega$ so the eigenvalue is one. Write $V_0=4\pi^4/3$, the volume of a ball with first Dirichlet eigenvalue one. Assume for contradiction that
$$
                |\Omega|/V_0\le v=2.043 .
$$
Choose four orthonormal real eigenfunctions $u_1,\ldots,u_4$ and extend by zero. For any real unit linear combination $u$ set
$$
                  D(u)=\int_{\mathbb R^3}\nabla u\,\nabla u^T .
$$
This matrix has trace one. We first prove
$$
              \det D(u)\ge\frac{1}{27(v-1)^2},
       \qquad b I_3\le D(u)\le a I_3,\quad b=0.229,\quad a=0.45 .     \tag{2}
$$

Indeed $u$ changes sign by simplicity and positivity of the first eigenfunction on a connected set. Each sign part has Rayleigh quotient one by testing with that part. Truncation on its open sign set gives the zero boundary condition there. To justify this also on arbitrary open sets, the sign part lies in $H^1_0(\Omega)$ and is continuous inside $\Omega$. Approximate it in $H^1_0(\Omega)$ by compactly supported functions, take their positive parts and take the minimum with the sign part truncated above a positive level. These minima have compact support inside the sign set and converge to the truncated sign part in $H^1$ by continuity of the lattice operations. Then decrease the level to zero.

By Faber–Krahn each sign set has volume at least $V_0$ and hence at most $(v-1)V_0$. Any volume-preserving linear map on space preserves these bounds. Applying Faber–Krahn to the two transported sign parts and adding yields
$$
                   \operatorname{tr}(B D(u))\ge(v-1)^{-2/3}
                   \quad (B>0,\ B=B^T,\ \det B=1).
$$
Here the change of variables is $x=B^{1/2}y$. A singular $D(u)$ would give infimum zero. Taking $B=(\det D(u))^{1/3}D(u)^{-1}$ gives the determinant bound. For any eigenvalue $s$ of $D(u)$ we have $\det D(u)\le s(1-s)^2/4$. The right side increases up to $1/3$ then decreases, and is below the required determinant at both stated endpoints. This proves (2).

For $1\le\alpha,\beta\le3$ define real symmetric four-by-four matrices
$$
        (M_{\alpha\beta})_{ij}=\int\partial_\alpha u_i\,\partial_\beta u_j .
$$
They are symmetric in both pairs of indices by integration by parts on the full space, first for smooth approximants. We need a joint bound
$$
                   \sum_{\alpha,\beta}\operatorname{tr}(M_{\alpha\beta}^2)
                                  \le 4C,\qquad C=0.395.             \tag{3}
$$

Let $S=\operatorname{tr}((D(u)-I_3/3)^2)$ denote the sum of the three squared deviations of its eigenvalues. The determinant is $1/27-S/6$ plus the product of the deviations. If that product is positive there is one positive deviation $d$ and two negatives summing to $-d$. Their product is at most $d^2/4$, and $S\ge3d^2/2$. Thus the product of all three is at most $(a-1/3)S/6$, also true for a nonpositive product. Equation (2) gives
$$
                   S\le S_0=\frac{6(1-(v-1)^{-2})}{27(4/3-a)} .
$$
For a real unit coefficient vector $c$ the entries of $D(u)-I_3/3$ are $c^T H_{\alpha\beta}c$ with $H_{\alpha\beta}=M_{\alpha\beta}-\delta_{\alpha\beta}I_4/3$. Integrate over the unit three-sphere with surface measure normalized to one. For any symmetric $H$ the mean of $(c^THc)^2$ is
$$
                    \frac{2\operatorname{tr}(H^2)+(\operatorname{tr}H)^2}{24}.
$$
Indeed in an eigenbasis the fourth moments of a coordinate and of two squared distinct coordinates are $1/8$ and $1/24$, by rotation through $\pi/4$ and expanding $(\sum c_i^2)^2=1$. Summing gives $\sum\operatorname{tr}(H_{\alpha\beta}^2)\le12S_0$. As $\sum_\alpha M_{\alpha\alpha}=I_4$, the left side of (3) is at most $4/3+12 S_0<4C$.

## 2. Fourier projection and the extra moment

Write $F_i(\xi)=\int e^{-ix\cdot\xi}u_i(x)\,dx$, set $F=(F_i)_{i=1}^4$ and put $p=F^*F$. For $\xi=r\theta$ with $|\theta|=1$ let
$$
       M(\theta)=\sum_{\alpha,\beta}\theta_\alpha\theta_\beta M_{\alpha\beta},
       \qquad x=\frac{F^*M(\theta)F}{p}\quad(p>0).
$$
In scalar estimates below $x$ denotes this quotient. Equation (2) implies $b\le x\le a$ since $M(\theta)$ is real symmetric and its quadratic form on real unit vectors is $\theta^TD(u)\theta$. Assign any value in this interval at $p=0$ or $r=0$.

The two spans of the $u_i$ and the $\partial_\theta u_i$ are orthogonal in $L^2(\Omega)$ by [the directional derivative identity](a-uniform-count-for-arbitrary-incident-directions.md#1-the-region-where-the-obstacles-differ), equation (1). This follows directly by applying $-\Delta-1$ to $(\theta\cdot y)u_i(y)$ and testing against $u_j$. The derivatives have Gram matrix $M(\theta)$. Project the exponential onto both spans. The Fourier transforms of the derivatives are $irF_i$ by zero extension, so
$$
             |\Omega|\ge p+r^2 F^*M(\theta)^{-1}F
                                \ge (1+r^2/x)p .                    \tag{4}
$$
The second inequality is Cauchy–Schwarz.

With $d\mu=d\xi/(2\pi)^3$, Plancherel gives
$$
       \int p\,d\mu=\int r^2 p\,d\mu=4,\qquad
       \int r^2 x p\,d\mu
          =\sum_{\alpha,\beta}\operatorname{tr}(M_{\alpha\beta}^2)\le4C .
                                                                    \tag{5}
$$
For the last equality expand $r^2 F^*M(\theta)F$ and use $\int \xi_\alpha\xi_\beta\overline{F_i}F_j\,d\mu=(M_{\alpha\beta})_{ij}$.

Take $L=1.98$ and $t=0.47$. From (5), the integral of $(L-r^2+t r^2(a-x))p$ is at least $4(L-1+t(a-C))$. Bound it from above by (4) where the multiplier is positive, dropping the other part. Integration in polar coordinates yields
$$
 \begin{aligned}
     I&=\int_0^\infty \max_{b\le s\le a}
         \frac{r^2s}{s+r^2}\big(L-r^2+t r^2(a-s)\big)_+\,dr,\\
     \frac{|\Omega|}{V_0}&\ge \frac{6(L-1+t(a-C))}{\pi^2 I} .
 \end{aligned}                                                      \tag{6}
$$
The [rational calculation](check_fourier_volume.py) gives $I<0.29884$, so (6) exceeds $2.046$ under the contradictory assumption $|\Omega|/V_0\le2.043$. This proves (1).

For completeness the calculation uses 10,000 equal intervals in $0\le r\le3/2$. Beyond this range the positive part vanishes. On each interval let $l,h$ be the minimum and maximum of $r^2$. Bound the increasing factor $r^2s/(s+r^2)$ at $h$ and the decreasing positive part at $l$. Before taking the positive part this gives
$$
            g(s)=\frac{hs(A-Bs)}{s+h},\qquad
            A=L+l(ta-1),\qquad B=tl .
$$
If $A\le Bb$ the upper bound is zero. Otherwise $g''(s)=-2h^2(A+Bh)/(s+h)^3\le0$. Any tangent line bounds $g$ above. The script chooses a rational point close to the critical point clipped to the interval, uses the larger of the two tangent endpoint values and rounds upward to a multiple of $10^{-12}$. Only the tangent inequality is needed. The total and all other numerical comparisons use fractions.

**What worked.** The derivative identity gives the denominator in (4). Using only the worst possible directional energy in (4) loses the improvement from the last integral of (5). That integral is controlled by the same matrices as the Fourier projection. The argument does not use a special symmetry of the region.

**Where it stops.** This is a necessary volume for disagreement. The volume can be larger, and there is no upper estimate here preventing that possibility. The factor $2.046$ in the contradiction depends on the assumed $2.043$ bound, so the conclusion is (1).
