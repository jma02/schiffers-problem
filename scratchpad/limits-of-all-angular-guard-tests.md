# Eliminating the unknown phase energy in the angular guard test

Let $Q$ be a smooth bounded connected guard, let $k^2$ be outside its empty Dirichlet spectrum, and let $a,p$ be the measured complex Cauchy data on its boundary with the outward normal. Use the [angular guard identities](angular-boundary-tests-for-the-buried-list.md). Write $N_Q$ for the strict empty Dirichlet count below $k^2$ and $h$ for the number of comparison edges to be tested. A proposed nonempty family must pass every finite family of linearly independent real analytic angular profiles at the **same** constant $c$.

Put $K=\operatorname{span}\{\cos,\sin\}$. The full pencil on periodic profiles is

$$
 M_Q(c)=B_Q+cA,\qquad A(f,g)=\int_0^{2\pi}(f'g'-fg)\,dt.
$$

Here $B_Q$ comprises the measured radial boundary term, the angular integral with the mean-zero density $s$, and subtraction of the empty interior Dirichlet-to-Neumann pairing. The boundary flux has to have integral zero. Positivity of the angular density requires $c\ge c_{\min}=-\operatorname{ess\,inf}s$. For any form on a space of profiles, use $n_{\le0}$ for the supremum of the dimensions of finite-dimensional nonpositive subspaces. The relevant profile space for the counting test is the real analytic periodic functions. This convention retains threshold directions whose profiles are analytic.

## What one guard can decide without an upper bound for its energy

Write $j=N_Q-3h$ and $d_0=n_{\le0}(B_Q|_K)$, both known. If $j<d_0$, the ordinary two real phases already exclude the proposed family. If $j\ge d_0+1$, **some arbitrarily large finite constants pass every angular profile simultaneously**. When the two-phase block is nonsingular, every sufficiently large $c$ has $n_{\le0}(M_Q(c))=d_0+1$. Thus without an independent upper bound for $c$, all angular profiles can force at most one additional occupied Dirichlet index beyond the ordinary two-phase test. The [certified disk guard](disk-guard-angular-inertia.md) attains that gain.

The form $B_Q$ is bounded on $H^1(S^1)$. The point requiring care is the trace map $L_af=|a|f(\arg a)$, with value zero at $a=0$. On the closed guard boundary $\Gamma$ let $J_\tau=\Im(\bar a\nabla_\tau a)$ and let $\mu_\tau$ be the angular pushforward of $|a|^2|\nabla_\tau\arg a|^2dS$ on $a\ne0$. For smooth $a$, tangential integration by parts gives

$$
 \int b'\,d\mu_\tau=-\int_\Gamma b(\arg a)\Im(\bar a\Delta_\Gamma a)\,dS .
$$

One can cut off $|a|<\epsilon$; the error is bounded by a constant times $\int_{0<|a|<2\epsilon}|\nabla_\tau a|^2\to0$. Hence $\mu_\tau$ has a bounded-variation density with essential supremum at most its mass divided by $2\pi$ plus $\int_\Gamma|a\Delta_\Gamma a|$. Using $\|f\|_\infty\lesssim\|f\|_{H^1(S^1)}$ and this density bound for the term involving $f'$ gives boundedness $L_a:H^1(S^1)\to H^1(\Gamma)$. The compact embedding into $H^{1/2}(\Gamma)$ therefore makes the empty boundary pairing compact on the profile space. The radial boundary term is bounded by the same one-dimensional Sobolev estimate. The term weighted by $s$ is bounded because $s$ is of bounded variation. In particular, for $c>c_{\min}$ the complete form is a coercive principal derivative form plus compact terms on $H^1(S^1)$ and has finite nonpositive index there. The arguments decided below can be carried out directly on analytic profiles even at $c=c_{\min}$.

The form $A$ is zero on $K$ and uniformly positive in $H^1$ norm on the high harmonics $H_+=\{1,\cos,\sin\}^\perp$ (Fourier orthogonality). Take the positive spectral subspace $K_+$ of the two-phase block. For sufficiently large $c$, $B_Q+cA$ is strictly positive on $K_+\oplus H_+$ by bounding the mixed term by Cauchy–Schwarz and absorbing it in the high-harmonic block. This positive subspace has codimension $d_0+1$. If the ordinary block is nonsingular, its negative subspace and the constant function generate a negative space of that same dimension for large $c$, since $A(1,1)=-2\pi$ and $A(1,K)=0$.

## The borderline case is an exact pair of scalar inequalities

It remains to decide $j=d_0$. Put $K_0=\ker(B_Q|_K)$ and $K_1=K\ominus K_0$, using the usual Fourier inner product. Let $U$ be the analytic profiles orthogonal to $K$, and put

$$
 V=\{f\in U:B_Q(f,e)=0\text{ for all }e\in K_0\},\qquad
 B_\sharp=B_Q|_U-B_Q(U,K_1)(B_Q|_{K_1})^{-1}B_Q(K_1,U).
$$

If $K_1$ is empty, omit the correction. Then for every real $c$

$$
 n_{\le0}(M_Q(c))=d_0+n_{\le0}\big((B_\sharp+cA)|_V\big).
$$

Indeed eliminate the nondegenerate $K_1$ block by congruence. The remaining coupling between $K_0$ and $U$ has rank $r$, independent of $c$. Choose $r$ profiles in $U$ pairing independently against $r$ directions of $K_0$. Together these form a nondegenerate block of inertia $(r,r)$ because its $K_0$ diagonal block vanishes and its mixed block is invertible. The other $\dim K_0-r$ elements of $K_0$ are permanent null vectors. To make a vector of $V$ orthogonal to the chosen $r$ profiles, add a combination of the paired $K_0$ vectors. This leaves the form on $V$ unchanged. Counting these finite blocks proves the identity, also when the supremal index is infinite.

Consequently the borderline passes at a scalar $c\ge c_{\min}$ exactly when, for every nonzero $f\in V$,

$$
 \begin{array}{ll}
 B_\sharp(f,f)>0, & A(f,f)=0,\\
 c>-B_\sharp(f,f)/A(f,f), & A(f,f)>0,\\
 c<-B_\sharp(f,f)/A(f,f), & A(f,f)<0.
 \end{array}
$$

This eliminates the unknown by comparing the supremum of the lower quotients (and $c_{\min}$) with the infimum of the upper quotients. An endpoint quotient is excluded if attained by a nonzero analytic profile of the indicated sign. The density bound $c\ge c_{\min}$ itself permits equality. Empty quotient collections impose no restriction. At a shared endpoint both strict families must be checked. These conditions decide the angular inequalities, without asserting existence of an obstacle from a passing test.

In fact the null-cone condition already puts every individual lower quotient strictly below every individual upper quotient. Normalize their vectors $f,g$ so that $A(f,f)=1$ and $A(g,g)=-1$. The matrix of $A$ in the coefficient plane of this pair has trace zero and opposite eigenvalues. Its two null lines therefore have Euclidean-orthogonal unit generators. The sum of their $B_\sharp$ values is the trace $B_\sharp(f,f)+B_\sharp(g,g)>0$. This gives the claimed strict ordering without an assumption on the mixed entry $A(f,g)$. When both quotient classes are nonempty, after testing all null profiles the remaining issues concern the density floor and possibly attained limiting endpoints.

## Moving the guard outward can only weaken its bound

Let $Q_1\Subset Q_2$ be two nonresonant guards and suppose there is a single measured Helmholtz continuation $U$ throughout the closed layer between them, with the appropriate boundary Cauchy data. Set

$$
 c_2=c_1+\frac1{2\pi}\int_{Q_2\setminus\overline Q_1}|U|^2|\nabla\arg U|^2 .
$$

For every finite angular profile space $P$, and every real $c_1$,

$$
 N_{Q_2}-n_{\le0}(M_{Q_2}(c_2)|_P)\ \ge\ N_{Q_1}-n_{\le0}(M_{Q_1}(c_1)|_P).
$$

To see this, take the regular empty Helmholtz lifts $h_{i,f}$ of the traces on the two guards. On $Q_1$ set $z_f=h_{1,f}-h_{2,f}$ and on the layer set $z_f=|U|f(\arg U)-h_{2,f}$. The trace match gives $z_f\in H^1_0(Q_2)$, form-orthogonal to $H^1_0(Q_1)$ by the Helmholtz equation inside $Q_1$. Let $q_2$ be the shifted Dirichlet form on $Q_2$. Direct subtraction gives

$$
 M_{Q_2}(c_2)(f,g)-M_{Q_1}(c_1)(f,g)=q_2(z_f,z_g).
$$

Indeed the pushforward of layer phase energy is $(s_2-s_1+c_2-c_1)dt$ by the layer current boundary identity and its mass. The radial boundary term is its oriented outer minus inner term. In expanding $q_2(z_f,z_g)$ the cross terms with the regular outer lifts cancel their own Dirichlet pairings by Green's formula. This argument uses only the measured continuation in the layer. The negative index of the $z$-form is at most $N_{Q_2}-N_{Q_1}$, by adjoining the strict negative empty eigenspace in $Q_1$. Adding a form of negative index $d$ increases the nonpositive index by at most $d$. This proves the inequality, also after taking the supremum over profile spaces. If $s_1+c_1\ge0$, the known nonnegative pushforward from the layer gives $s_2+c_2\ge0$ as well. Thus one smaller guard dominates every larger guard accessible through such a layer. Guards reached on different unverified branches cannot be compared this way.

## A limitation for every guard exterior to a verified wall

Let $W$ be a smooth connected verified obstacle and use its exterior solution in every guard $Q$ strictly enclosing $W$. Denote the empty Dirichlet count at or below threshold in $W^\circ$ by $N_W^{\le}$. **If $N_W^{\le}\ge 3h+3$, every one of these nonresonant guards simultaneously passes all the angular inequalities for $h$ comparison edges of putative buried candidates.** This includes resonant $W$.

Indeed choose any fictitious $c_W>0$, and on each guard use the scalar obtained by adding the known exterior-layer energy to it as above. The native trace on the original wall is zero and its hypothetical angular form is $c_W A$, with nonpositive index three. In $W^\circ$ put $z_f=-h_{Q,f}$, and outside $W$ put $z_f=|U_W|f(\arg U_W)-h_{Q,f}$. The formal layer subtraction is still exact: $M_Q(c_Q)=c_W A+q_Q(z,z)$. The $z$-form is orthogonal to $H^1_0(W^\circ)$. Its negative index is at most $N_Q-N_W^{\le}$, even at resonance. In fact its negative space and the entire nonpositive empty spectral space in $W^\circ$ form a direct nonpositive space in nonresonant $Q$. Consequently $n_{\le0}(M_Q(c_Q))\le3+N_Q-N_W^{\le}$. Positivity of the density on every guard follows by adding the known layer pushforward to $c_Wdt$. These statements hold for all guard shapes at once with the same fictitious inner constant. Independent upper bounds or discrete restrictions on that constant, when available, must still be enforced.

For a nonresonant $W$ with a smooth measured continuation across its wall, the same limitation extends to every compatible guard containing a sufficiently small inward parallel $Q_\epsilon$. Fix $c_W>0$ and subtract the phase energy of the known thin layer to obtain $c_\epsilon\to c_W$. On the parallel the measured trace $a$ and its tangential gradient tend uniformly to zero, while $p$ and $\Delta_\Gamma a$ stay bounded. The surface density estimate above now gives $\|L_a\|_{H^1\to H^1}\to0$. The empty interior DtN maps remain bounded after the parallel boundary identification by nonresonance and continuity of the pulled-back Dirichlet problem. The boundary radial term tends to zero, and $s_\epsilon\to0$ uniformly up to null sets since its mean is zero and its distributional derivative has total variation at most $\int|\bar a p|\to0$. Thus $\|B_{Q_\epsilon}\|\to0$ on $H^1(S^1)$. The form $M_{Q_\epsilon}(c_\epsilon)$ is positive on all high harmonics for sufficiently small $\epsilon$, so its nonpositive index is at most three. Also $s_\epsilon+c_\epsilon>0$ and $N_{Q_\epsilon}=N_W$. The result for larger guards follows by the layer comparison. The smooth continuation and nonresonance in this last collar statement are additional hypotheses. The exterior-wall limitation requires neither continuation into the material nor nonresonance of $W$.

## If the outer wall itself belongs to the tested family

Suppose the family explicitly includes $W$ and all its other members are contained in $W$. Its filled join is $W$, so the true $c_Q$ on each enclosing guard is just its known exterior-layer energy divided by $2\pi$. Let $e_W$ be the dimension of the real physical quadratures of $U_W$ extending as Helmholtz solutions through the whole of $W$. Then $e_W\le1$. Two independent extensions would give an entire continuation of the complex total field, making its entire outgoing scattered part vanish by Rellich uniqueness, contrary to the incident plane having no zeros on the wall. At this **exact** constant every enclosing guard satisfies

$$
 N_Q-n_{\le0}(M_Q(c_Q))\ \ge\ N_W^{\le}-e_W .
$$

Indeed the corrected angular lifts $z_f$ for the actual $W$ are form-orthogonal to $H^1_0(W^\circ)$. The map from analytic profiles to these lifts is injective. A zero lift gives a zero regular Helmholtz lift on a material ball, hence on all of $Q$, and the profile vanishes throughout the phase interval of an exterior fluid ball. More generally, a $z_f$ belonging to the whole nonpositive spectral space in $W^\circ$ vanishes outside $W$. Its empty lift $h_f$ therefore equals $|U_W|f(\arg U_W)$ on the exterior layer. There the Helmholtz equation at a nonzero point gives $\rho(f''+f)(\theta)|\nabla\theta|^2=0$. There is a fluid ball with nonzero phase gradient by independence of the native quadratures. Analyticity of $f$ now forces $f''+f=0$ throughout the phase circle. Thus $h_f$ extends precisely a first-harmonic physical quadrature through $W$, and the intersection with the material spectral space has dimension at most $e_W$. Adding the two nonpositive spaces and using nonresonance of $Q$ proves the displayed inequality. In particular this exterior test cannot rule out $h$ comparison edges when $3h\le N_W^{\le}-e_W$, even using the exact scalar fixed by the outer wall.
