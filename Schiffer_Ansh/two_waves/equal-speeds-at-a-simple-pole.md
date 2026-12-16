# Two zeros of equal leading speed at a simple pole

Work in the plane at any $k>0$. Suppose the two sound-soft walls have the [exterior accesses](same-endpoint-on-different-sheets.md) of Section 1 there. In particular a real analytic exposed arc of one wall and a real analytic arc of the other give zeros of the same physical field. Suppose in a common local parameter $v$ the two horizontal coordinates $q_i,q_o$ are holomorphic through $v=0$, with common value $a$ in the physical exterior. The vertical coordinate $Y$ has a simple pole there. Assume that the horizontal germs are distinct and at least one derivative is nonzero. After interchanging the labels locally if necessary, put
$$
                  t=q_i-a,\quad q_o=a+t h(t),\quad
                  Y=B/t+C+O(t),\quad B\ne0,\quad
                  \lambda=h(0),\quad |\lambda|\le1 .                \tag{1}
$$
Here $q_i,q_o$ are functions of the continued parameter, and $h$ is holomorphic at zero. A single access to this end suffices. There is no condition on how the paths wind about the individual components of material.

**Theorem.** If $|\lambda|=1$, the walls cannot have equal full complex far fields for **even one prescribed plane wave**. More generally a single matching wave requires $0<\lambda<1$, with $\lambda$ real. For **any two distinct prescribed waves** the patterns cannot agree for both, for any $\lambda$ in (1), including for opposite incidence.

**Corollary.** The exclusion for two waves holds for every simple pole at the stated common endpoint, even if both derivatives are zero. Indeed in that case both horizontal displacements are $O(v^2)$, so [the slower growth theorem](subcritical-escape-of-two-zero-curves.md), Section 5 with pole order one, rules out even a single matching wave.

The new case is equal absolute values of the two derivatives, in particular when their ratio is an irrational rotation. In the [earlier simple pole proof](two-local-arcs-and-two-waves.md), a compactness argument used evaluation strictly inside a unit disk. Evaluation at another point on its boundary does not give the same compactness. We prove a local result explaining why there can be only finitely many independent solutions, with one explicit possible exception. The real wall equations exclude that exception for equal speeds.

## 1. A local alternative for the two zero curves

Translate $X$ by $a$ for the local calculation. On the logarithmic cover of a punctured $t$ disk consider holomorphic solutions on a fixed horizontal disk about $X=0$ satisfying
$$
      U_{Xt}=-pY'(t)U,\qquad p=k^2/4,\qquad
                   U(t,t)=U(t h(t),t)=0 .                          \tag{2}
$$
In this notation $U(X,t)$ is the field after substitution of $Y(t)$. Take $\lambda\ne0$. We prove that the solution space is finite dimensional unless, identically near zero, for some constant $A$,
$$
                   h(t)=\lambda,\qquad Y=B/t+C+BA t .              \tag{3}
$$
The statement applies on any sufficiently small fixed product of disks as above. It suffices to prove the assertion for the span of any family closed under turns in both directions.

Set $z=X/t$ and $F(z,t)=\partial_z[U(tz,t)]$. With $D=z\partial_z$, $Jf(z)=\int_1^z f(x)\,dx$ and $\alpha=pB\ne0$, one obtains
$$
   U(tz,t)=JF(z,t),\qquad
    tF_t=(D+1)F+K(t)F,\quad K(t)=-p t^2Y'(t)J,\qquad
                     JF(h(t),t)=0.                                \tag{4}
$$
The derivative $F_t$ holds $z$ fixed. The primitive is based at the first zero. Fix $R>\max(1,|\lambda|)$ and take $r_0>0$ so small that both evaluations are strictly inside the disk of radius $R$ and the scaled disk is available when $0<|t|\le r_0$. Use the Hilbert space with norm $\|f\|^2=\sum_{j\ge0}|f_j|^2R^{2j}$ on Taylor coefficients. The primitive from zero is compact by its factors $R/(j+1)$, so $J$ too is compact, since the change in base point has rank one. We have $K(t)\to\alpha J$ in norm.

Use $t=r_0 e^{-s+i\theta}$, $s\ge0$. On a radius the diagonal part of (4) evolves by multiplication by $e^{-(j+1)s}$ from time zero, and on a circle by $e^{i(j+1)\theta}$ from angle zero. Variation of constants with the bounded $K(t)$ gives bounded evolution on finite radial intervals and bounded angle intervals. The bound for any one turn is uniform in $s$, by the exponential series estimate for iterated integration. Here the negative sign on the radius and the factor $i$ on the circle come from the parametrization.

Let $W$ be the Hilbert closure of the actual initial data $F(\cdot,r_0)$. These determine their solutions by (4). For data in $W$ use the continuous extensions of radial and circular evolution. The extensions still satisfy both zero identities, agree whichever order is used to reach $(s,\theta)$, and give holomorphic functions of $z,t$ on the lifted interior. Indeed on compact subsets these statements follow by uniform approximation by the actual solutions, using the evolution bounds and bounded evaluation on interior $z$ disks.

Write $M_s$ for evolution through a positive turn starting at $r_0 e^{-s}$ and $M=M_0$. We use two properties on the full Hilbert space,
$$
       M_s-I\text{ is compact},\qquad
                 M_s\longrightarrow M_\infty\ \text{in norm},      \tag{5}
$$
where $M_\infty$ is the turn for the constant coefficient $K=\alpha J$. For the first assertion the diagonal turn is the identity. In each higher iterated integral there is a compact factor. The rotations and their adjoints are strongly continuous, so multiplication on either side of a compact operator makes these products norm continuous in the integration variables, by finite rank approximation. Integrals and the norm-convergent sum preserve compactness. The second assertion follows by replacing $K(t)$ by $\alpha J$ in the same series. The space $W$ is preserved by $M$ and $M^{-1}$ by construction.

## 2. An infinite space would give arbitrarily large orders

For each large integer $N$ split the norm at degree $N$ on the positive radius. Let $L$ be the norm in degrees below $N$, $H$ the norm in degrees at least $N$. For a nonzero solution we have
$$
 \begin{array}{ll}
          L'\ge-(N+1/8)L & \text{if } H\le2L,\\
          H'\le-(N+7/8)H & \text{if } L\le2H ,
 \end{array}                                                       \tag{6}
$$
where the prime is the $s$ derivative. These estimates are uniform for $N$ large. For the second, the norm of the projection of $K(t)$ to degrees at least $N$ tends uniformly to zero. For the first, split the output of $K(t)$ at a fixed large $m<N$ with upper tail norm at most $\epsilon$. In the derivative of $L^2/2$ the diagonal term is at least $-NL^2+(N-m)\|P_{<m}F\|^2$. The absolute perturbation is at most
$$
                 \sqrt5\,L\big(C\|P_{<m}F\|+\epsilon L\big)
$$
in the stated region. Choose $\epsilon$ small and then $N$ large, completing the square. The estimates hold for actual solutions by differentiation and pass in integrated form to $W$. Alternatively the positive radial evolution differentiates in the Hilbert norm for $s>0$, since $DK(t)$ is bounded and the diagonal evolution maps initial data into the domain of $D$ for $s>0$. A solution zero at a positive time would vanish at all later times and hence everywhere by holomorphy and continuity at zero time.

It follows that $H\le L$ persists strictly forward once attained. Indeed on $1/2\le H/L\le 2$ its logarithm has derivative at most $-3/4$. In this case eventually $H\le L/2$ and $\|F\|$ is bounded below by a positive multiple of $e^{-(N+1/8)s}$. If the region is never entered, $H>2L$ throughout and
$\|F(s)\|\le 2 e^{-(N+7/8)s}\|F(0)\|$.

Consequently the nested subspaces
$$
           W_N=\{f\in W:\|F(s)\|=O(e^{-(N+1/2)s})\}
$$
are closed, since their members are characterized by $H\ge2L$ for all times. They are invariant under both turns, by the uniform angle estimates at each radius. They have codimension at most $N$ in $W$. Indeed in any $(N+1)$-dimensional subspace choose unit data killing the first $N$ coefficients at a sequence of times tending to infinity, a separate choice at each time. A convergent subsequence gives a unit vector never entering $H\le L$, by strict persistence and continuity. Finally $\bigcap_N W_N=0$ by the tail condition at $s=0$.

If $W$ is infinite dimensional, arbitrarily large $N$ have $W_N/W_{N+1}$ nonzero and finite dimensional. Choose an eigenvalue $\mu$ of the induced turn there. We claim that $\mu\ne1$ for all sufficiently large such $N$.

Indeed, if $\mu=1$, take $f\in W_N\setminus W_{N+1}$ with $(M-I)f\in W_{N+1}$. Write $F(s)$ for its radial evolution. The bounds at $N+1$ give
$$
               \|(M_s-I)F(s)\|/\|F(s)\|\longrightarrow0 .
$$
For large $s$ the norm below $N$ is at most half the total norm, as is the norm above $N$ by entry at cutoff $N+1$. Thus the single weighted coefficient at $N$ has modulus at least $1/\sqrt2$ after normalization. A weak subsequential limit of $F(s)/\|F(s)\|$ lies in $\ker(M_\infty-I)$ by (5), has norm at most one and retains that coefficient bound.

But $\ker(M_\infty-I)$ is finite dimensional. To see this, expand a periodic orbit for the limiting angular equation in Fourier modes $e^{i l\theta}$, $l\in\mathbb Z$. If $f_l$ is its mode and $P=J f_l$, then
$$
                zP''+(1-l)P'+\alpha P=0,\qquad P(1)=0 .            \tag{7}
$$
The equation follows coefficientwise by integration in the angle, or by bounded evaluation on smaller disks. The recurrence for the coefficient of $z^j$ in $P$ is $j(j-l)P_j=-\alpha P_{j-1}$ for $j\ge1$. The first term is at degree $\max(l,0)$, with at most one free coefficient. After normalizing that term, the sum of the absolute values of all later terms at 1 is at most $\exp(|\alpha|/(1+|l|))-1$. Therefore only finitely many $l$ can occur. The unit ball of this finite-dimensional kernel has uniformly small high coefficients, contradicting the bound at arbitrarily large $N$. This proves the claim.

Since $\mu\ne1$, we obtain an actual eigenvector in $W_N$ with eigenvalue $\mu$. Indeed $M-\mu I$ is not onto $W_N$ because of the quotient, and it is a nonzero scalar times the identity plus a compact operator there by (5). The compact operator alternative implies a nontrivial kernel. For clarity, if such an operator were injective, compactness would make it bounded below by testing any sequence of unit approximate null vectors. All powers would then have closed range. Failure of surjectivity would make those ranges strictly decreasing by injectivity. Unit vectors in successive ranges orthogonal to the next range would have images under the compact part separated by at least the modulus of the scalar, a contradiction.

Choose $\sigma$ with $e^{2\pi i\sigma}=\mu$. For this eigenvector $t^{-\sigma}F$ is single valued on the punctured disk. Its growth is at most polynomial in $1/|t|$ in Hilbert norm by $W_N$ and the uniform turn bounds. Thus it has a Laurent series with finite principal part. Using $U=JF$ in scaled variables, the leading power $t^{-\gamma}$ satisfies
$$
                     -\Re\gamma\ge N+1/2,\qquad
                            \gamma\notin\mathbb Z .                 \tag{8}
$$
The bound follows from the radial decay, and taking a primitive does not kill a nonzero coefficient. We have proved that an infinite-dimensional space gives infinitely many distinct such exponents. No assertion about completeness of the eigenvectors of the turn is used.

## 3. Comparing the two zero locations coefficient by coefficient

Put $w=B/(Y-C)=t+O(t^3)$ and $\xi=X/w$. In these coordinates each solution from (8) has a convergent expansion
$$
      U(w\xi,t(w))=w^{-\gamma}\sum_{l\ge0}w^l U_l(\xi),
           \qquad
      \xi U_l''+(1+\gamma-l)U_l'+\alpha U_l=0 .                     \tag{9}
$$
The expansion follows by substitution on a slightly smaller disk still containing 1 and $\lambda$. The equation follows from $U_{Xw}=\alpha w^{-2}U$ at fixed $X$. The space of profiles at each order has dimension one by the Taylor recurrence and nonintegrality of $\gamma$. Write $P=U_0\ne0$. The two scaled zeros tend to $1,\lambda$ so $P(1)=P(\lambda)=0$. Both roots are simple by ordinary differential equation uniqueness. If $\lambda=1$, the two distinct zeros approaching 1 are impossible by the simple zero, proving finite dimensionality in that case.

Suppose $\lambda\ne1$. To compare orders define
$$
      P_0=P,\qquad P_{l+1}=(\gamma-l)P_l+\xi P_l' .
$$
Each $P_{l+1}$ is nonzero and solves the equation of order $l+1$, by (9) and $P_{l+1}'=-\alpha P_l$. At either $\rho=1,\lambda$ define $H_l(\rho)=P_l(\rho)/(\rho P'(\rho))$. Then
$$
       H_0=0,\quad H_1=1,\qquad
       H_l=(\gamma-l+1)H_{l-1}-\alpha\rho H_{l-2}\quad(l\ge2).       \tag{10}
$$
For $l\ge1$ this is monic of degree $l-1$ in $\gamma$. For $l\ge3$ its difference between $\rho=\lambda$ and $\rho=1$ has leading term
$$
                      -(l-2)\alpha(\lambda-1)\gamma^{l-3}.          \tag{11}
$$
This follows at once by induction in (10), starting with $H_2=\gamma-1$.

The scaled zero locations are
$$
             \xi_1=t(w)/w,\qquad \xi_\lambda=t(w)h(t(w))/w .
$$
The coefficient of $w$ in $\xi_1$ is zero. Inserting $\xi_1$ in (9) at order one forces $U_1=0$ by $H_1=1$. The second zero therefore has no term of order one either. Write $\xi_\rho=\rho(1+a_\rho w^2+O(w^3))$. At order two $U_2$ is a multiple of $P_2$, and (10) gives $a_1=a_\lambda=:A$.

The coefficient $A$ has a special role. We construct exact formal profiles for the comparison curves
$$
                    w=\frac{u}{1+A u^2},\qquad X=\rho u .
$$
In the coordinate $\zeta=X/u$ the formal solution is
$$
 u^{-\gamma} P(\zeta)\sum_{j\ge0} d_j u^{2j}\zeta^j,\qquad
      d_0=1,\qquad j(\gamma-j)d_j=\alpha A d_{j-1}\quad(j\ge1).
                                                                    \tag{12}
$$
Indeed at fixed $X$ the equation becomes $U_{Xu}=\alpha(u^{-2}-A)U$. Applying the left profile operator of (9) with $l=2j$ to $\zeta^jP(\zeta)$ gives $j(\gamma-j)\zeta^{j-1}P(\zeta)$, proving (12). Its zeros include both $\zeta=\rho$. Inverting $w=u/(1+A u^2)$ at zero and expanding at fixed $\xi$ gives a solution of (9) with the same leading term $P$. Its two zero locations $\rho u(w)/w$ agree with the actual ones through order two. Only finite coefficients of this comparison are needed.

If either location first differs from its comparison at order $l\ge3$, write the differences at that order as $\rho e_\rho$, not both zero. The locations and their comparison are independent of $\gamma$. Exclude the finite set of roots of $H_j(1)$ for $1\le j\le l$. At successive orders below $l$ the first zero forces the profiles to agree, since the difference at each step is a multiple of $P_j$ vanishing at 1. At order $l$ the difference is a multiple of $P_l$, so subtraction at both roots gives
$$
                        e_1 H_l(\lambda)=e_\lambda H_l(1).          \tag{13}
$$
For infinitely many $\gamma$ this would be a polynomial identity. Its leading coefficient forces $e_1=e_\lambda$, and (11) forces both to vanish. This contradiction proves that the two locations agree to all orders. Holomorphy gives $t(w)=u(w)$ and $h=\lambda$, which is exactly (3). This proves the local alternative.

## 4. Returning to the physical walls

Restore the translation by $a$. Suppose a plane wave matches. The horizontal traces in (1) can be taken on the same determination at the pole. Indeed the two opposite escapes needed by [the winding theorem](same-endpoint-on-different-sheets.md) come from the inverse of the simple pole on opposite rays. The horizontal tracks have finite length there and lie in a common disk about $a$ in the physical exterior. The proof of that theorem gives zero difference of the two horizontal germs on the original physical slices, since every component of nonzero relative winding has an individually vanishing exterior layer. This also holds for their complex conjugates. The equality of germs persists along the common vertical continuation. Thus we have (2), also on all further turns since the two zero locations are single valued near the pole.

If (3) holds, on the first real arc the relation
$$
              \bar X=S(X),\qquad
              S(X)=C+\frac{B}{X-a}+BA(X-a)                         \tag{14}
$$
follows by continuation back along the arc access. The identity can be continued in polynomial form after clearing the denominator. Therefore $\overline{S(\overline{S(X)})}=X$ as a rational identity, first on the arc and then everywhere. A rational map with a rational inverse has degree one, while (14) has degree two for $A\ne0$ because $B\ne0$. Hence $A=0$. Now $(\bar X-C)(X-a)=B$ on the arc, forcing $C=\bar a$ and $B>0$. Indeed with $z=X-a$ the imaginary part of $|z|^2+(\bar a-C)z=B$ would otherwise confine $z$ to a line, on which the real quadratic cannot be constant on an arc. The same identity on the other real arc uses $\lambda B$ in place of $B$. Consequently $\lambda$ must be positive real. For equal speeds this gives $\lambda=1$, contradicting distinct germs in (3).

It remains to explain why a finite-dimensional space implies the claimed exclusions. We include the details needed to apply [Sections 3 and 4 of the earlier proof](two-local-arcs-and-two-waves.md) to the present paths. Let $\mathcal V$ be the span of the physical solutions, their physical conjugates complexified separately, and all their turns at (1). For $\lambda\ne0$ outside (3), Sections 1–3 make $\mathcal V$ finite dimensional. If $|\lambda|<1$, including zero or (3), Section 3 of the earlier proof already gives this conclusion. That step uses only (2), a fixed horizontal disk and $|h|<1$ uniformly on a small circle. The physical path in the earlier example plays no role there.

Let $M$ again denote one turn. A solution fixed by $M$ has a leading profile as in (9) with $\gamma$ an integer and $P$ its leading profile, by the radial bound for (4) on a full turn and Laurent expansion. Its nonzero roots are simple. Thus $\lambda=1$ leaves no fixed solution. For any nonzero root $\rho$ one has $\alpha\rho>0$ real. In fact, putting $n=|\gamma|$ and $g(r)=r^\gamma P(\rho r^2)$ for $0<r\le1$ gives
$$
   (r g')'+(4\alpha\rho\,r-n^2/r)g=0,\qquad g(1)=0,\qquad
                 g(r)=c r^n(1+O(r^2)),\quad c\ne0 .
$$
The behavior at zero follows from the coefficient recurrence in (7). Multiplication by $\bar g$ and integration give
$$
    4\alpha\rho\int_0^1 r |g|^2\,dr
                 =\int_0^1 \left(r|g'|^2+n^2 |g|^2/r\right)dr>0 .
$$
Taking $\rho=1,\lambda$ shows that for $\lambda\ne0$ a fixed solution requires $\lambda>0$. This excludes all remaining equal speeds if we can show that at least one fixed solution is required.

For that purpose the return from the pole is essential. A turn increment $(M-I)U$ at the starting slice is entire in $X$ with bound $C_1\exp(C_1\sqrt{1+|X|})$. Integrate
$$
            U_t(X,t)=-pY'(t)\int_a^X U(S,t)\,dS+U_t(a,t)
$$
at fixed $X$. The constant-base primitive commutes with itself, and $Y$ returns to the same value. Thus the increment comes just from the scalar forcing integrated against
$$
       \sum_{j\ge0}\frac{[-p(Y_{\rm end}-Y(t))(X-a)]^j}{(j!)^2}.
$$
On any compact return path the bound persists by the same formula, including the term from the entire initial data, whose $j$-fold primitive along the straight segment costs at most $|X-a|^j/j!$ times the maximum there. The solutions themselves can be carried back on the horizontal exterior cover by the primitive based at the available zero, as in [Section 2 of the winding proof](same-endpoint-on-different-sheets.md). The marked analytic boundary point is crossed using its local germ or the other zero. This calculation applies on an open patch of physical starting slices.

On such slices the incident terms of a plane wave and its physical conjugate have distinct opposite nonzero exponential rates in $X$. Their scattered parts grow at most as $C_1\exp(C_1\sqrt{1+|X|})$ along exterior rays with fixed access, by the Green formula as in [the return calculation](one-wave-at-a-simple-pole.md). Taking rays maximizing the respective incident terms proves independence modulo $(M-I)\mathcal V$. Hence
$$
                 \dim\ker(M-I)=\dim\mathcal V/(M-I)\mathcal V\ge2 .
$$
This proves the equal-speed exclusion and the exclusion of nonreal and negative ratios.

Finally for $|\lambda|<1$ the rest of the argument is exactly the algebra and angular expansion of [Section 4 of the local two-wave proof](two-local-arcs-and-two-waves.md). We specify the inputs to that result. The integer profiles at 1 have a common nonzero Bessel zero, so there are at most two possible leading orders, $n$ and $-n$, by the common-zero theorem used there. If $\lambda=0$ only one can vanish also at zero. If the two incidences are nonopposite, four independent incident exponentials are required in the quotient above. For opposite incidences the two quotient dimensions already come from one incidence and its conjugate. The scattered difference $u^s_1-\overline{u^s_2}$ and its conjugate therefore have entire horizontal traces on the physical starting patch. The angular calculation there uses their zero change on a circuit about all material and the polynomial bound on the slices $X=a$ near the simple pole. The circuit is available in the connected exterior, the polynomial bound follows from (4), and $a$ is a physical fluid point. It forces the outgoing field to have only finitely many angular orders about $a$ and thus to vanish by regularity there, which is impossible. This completes the theorem.

**What worked.** A large number of independent solutions would force many distinct powers in (9). The exact comparison (12) handles the coefficient of order two, where the direct difference in (11) is zero. All later orders are determined by the two zeros. The [checks](check_equal_speeds.py) test the profile recurrence, its first differing coefficient and the comparison family.

**What remains.** Arbitrary walls need not admit these two analytic continuations to a common exterior point. A multiple pole in a common parameter can also give fractional powers when using $t$ in (1). The finite-dimensional argument above uses integral shifts of the leading exponent and does not address all such branches. The theorem does not establish uniqueness for arbitrary prescribed pairs.
