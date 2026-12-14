# Mixtures near a rough limiting set, with pockets between competitors

Fix the sound-soft obstacle $D$, frequency $k>0$ and distinct directions of
[the crossing-wall theorem](mixtures-with-crossing-walls.md). Thus $P,Q$ are the two prescribed incident plane waves in $\mathbb R^n$, $n\ge2$, and $F_H$ denotes the full complex far field for $H$. A match is a nonempty bounded sound-soft solid $H$ with $C^2$ boundary and connected exterior $E_H$ for which
$$
         F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q)
                  \quad\text{for some }(\alpha,\beta)\ne(0,0).
$$
The ratio is allowed to depend on the obstacle.

Let $K$ be any nonempty compact set with connected complement $E=\mathbb R^n\setminus K$. It need not itself be an obstacle. Write $B_r$ for a ball of radius $r$ and put
$$
           V_*=\frac{(2\pi)^n}{2|B_{\sqrt2 k}|}.
$$

**Theorem.** Given $0<s<V_*$, there is $\epsilon>0$ such that only finitely many matches satisfy
$$
\begin{aligned}
  &\sup_{x\in\overline H}\operatorname{dist}(x,K)<\epsilon,
       \qquad
    \sup_{x\in\partial K}\operatorname{dist}(x,\overline H)<\epsilon,\\
  &|(\operatorname{int}K)\cap E_H|\le s,\qquad E\cap E_H
                   \ \text{connected}.
\end{aligned}
\tag{1}
$$
In fact the only possibility for sufficiently small $\epsilon$ is a match with $\overline H=K$. There is no condition on intersections of two or more competitor exteriors with one another.

In (1), air can remain deep inside the limiting material, subject to the volume bound. If $K$ has empty interior the volume condition is automatic, even for a set of positive Lebesgue measure. For instance no sequence of matches can collapse onto a closed planar segment while each competitor and the segment have connected common exterior. More generally, if closed competitors converge to a compact set in Hausdorff distance, one can take $K$ to be that limit with its bounded complementary components filled in. The two distance conditions then hold in the limit, since the outer boundary belongs to the original compact set. The last line of (1) must still be checked.

We give the proof including how to handle a possible loss of energy inside $K$. The sign argument for the fields is from [Sections 3–4 of the crossing-wall theorem](mixtures-with-crossing-walls.md). The earlier [smooth-limit result](no-smooth-accumulation-of-mixtures.md) used a normal direction on the limiting wall.

## 1. What can happen on the limiting boundary?

If finiteness fails there is a sequence of distinct matches $H_i$ satisfying (1) for $\epsilon_i\to0$. Use the [fixed-mixture finite list](one-equal-amplitude-measurement.md) to take distinct ratios, and normalize as in the crossing-wall proof. Write $E_i=E_{H_i}$ and $u_i$ for the total field, extended by zero in $\overline H_i$. On the outer collar of a common large ball $B$ we have
$$
  u_i=f+t_i g,\qquad 0\ne t_i\to0,\qquad
  t_i/|t_i|\to\tau,\qquad |\arg(t_i/\tau)|<\pi/12 ,
\tag{2}
$$
where $f,g$ are the reference fields for $P+z_* Q,Q$ after a possible interchange of the directions. Use a ball enclosing all the sets with a margin.

The functions $f,g$ continue as single-valued analytic solutions $a,b$ on $E$. Indeed every compact path from the outer collar in $E$ is in $E_m$ for all sufficiently large $m$. Two such fields $u_m$ determine both continuations by solving (2) on the path. For any two paths to the same point use the same two sufficiently late indices. Since $E\cap E_i$ is connected,
$$
                            u_i=a+t_i b\quad\text{on }E\cap E_i
\tag{3}
$$
for **every** $i$.

We claim that at each point of $\partial K$ **at most one** of the values $u_i$ can be nonzero. In fact suppose $p\in\partial K\cap E_i\cap E_j$, $i\ne j$, and $u_i(p)\ne0$. In a small ball $V$ about $p$ disjoint from the two closed solids and with $u_i\ne0$ throughout, form
$$
       b_*=(u_i-u_j)/(t_i-t_j),\qquad a_*=u_i-t_i b_* .
$$
These extend $a,b$ from $V\cap E$ by (3). The analytic function
$$
  G=\left|(b_*\nabla a_*-a_*\nabla b_*)\wedge
            \overline{(b_*\nabla a_*-a_*\nabla b_*)}\right|^2
\tag{4}
$$
is nontrivial by [the rank calculation at infinity](one-equal-amplitude-measurement.md#1-the-quotient-of-the-two-total-fields-has-real-rank-two-somewhere) and connectedness of $E$. The wedge denotes all two-row minors.

There are wall patches tending to $p$ for distinct indices $m$ on which
$$
                          G=0,\qquad a_*+t_m b_*=0 .
\tag{5}
$$
Indeed in each shrinking ball about $p$ inside $V$ take a point of $E$. It is free of late solids by the first distance condition, and each late solid meets the ball by the second. Follow a segment from the point to the first wall of such a solid. By (3) the analytic expression $a_*+t_m b_*$ agrees with $u_m$ near the start and thus up to this wall from the fluid. It vanishes on a whole patch by connectedness of the local fluid side. Taking tangential derivatives proves the first equation in (5).

Here is a local analytic argument excluding (5), even when the patches shrink arbitrarily fast. Choose a real axis through $p$ along which the restriction of $G$ is nontrivial and whose direction is transverse to each selected patch at its chosen point. Avoid the zero set of the first nonzero Taylor polynomial at $p$ and countably many tangent hyperplanes, possible by Baire's theorem. In coordinates $(y,z)$ centered at $p$ with last axis so chosen, complexify the real analytic functions $G,a_*,b_*$. Choose a small circle $|z|=r$ on which $G(0,z)$ is nonzero. On a sufficiently small product of a complex ball in $y$ and $|z|\le r$, the boundary circle stays free of zeros for each $y$, and $a_*+t_i b_*$ is nowhere zero. The zeros of $G(y,\cdot)$ in the disk have a fixed finite count with multiplicity. The product
$$
         R(y,t)=\prod_{\substack{G(y,z)=0\\ |z|<r}}
                       \big(a_*(y,z)+t b_*(y,z)\big)
\tag{6}
$$
is analytic in $y$ and polynomial in $t$. For example the sums of powers of the factors are contour integrals of those powers times $G_z/G$ divided by $2\pi i$, and Newton's identities give the product. Each sufficiently late selected patch projects onto an open real set of $y$ in this ball by transversality. Hence $R(y,t_m)$ vanishes there, and by analyticity throughout the ball. This gives infinitely many roots of $R(0,t)$ although $R(0,t_i)\ne0$. The claim follows since a nonzero value of a field lies in its own exterior.

## 2. Separating the exterior and interior contributions

Use the Hermitian forms in [equation (7) of the crossing-wall proof](mixtures-with-crossing-walls.md),
$$
 q(h,l)=\int_B(\nabla h\cdot\nabla\bar l-k^2 h\bar l),
  \qquad J(h,l)=q(h,l)-\int_{\partial B}\partial_r h\,\bar l ,
$$
on functions with outer collar values in the span of $f,g$. In particular $J(u_i,u_i)=0$. We use the following compactness argument for $h_i=u_i$ and later for a difference quotient. Assume that

* the sequence is eventually fixed or convergent pointwise on $E$, with converging collar coefficients and $q(h_i,h_i)$ bounded above,
* on $\operatorname{int}K$ the nonzero set of each $h_i$ has volume at most $s$,
* the functions are continuous near the closed ball, and at each point of $\partial K$ at most one $h_i$ is nonzero.

Only the first application needs the last assumption in this precise form. We explain the modification for the second application below.

Then $h_i$ is bounded in $H^1(B)$. Otherwise divide a subsequence by its diverging norms. The normalized sequence has a further subsequence converging weakly in $H^1$, strongly in $L^2$ and almost everywhere to $h$, with $q(h,h)\le0$. Its limit vanishes on $E\cap B$ and almost everywhere on $\partial K$, so $h\in H^1_0(B)$ and $|\{h\ne0\}|\le s$ by Fatou's lemma. The [Fourier volume estimate](one-equal-amplitude-measurement.md#2-why-the-exceptional-set-is-countable) forces $h=0$. Indeed if $q(h,h)\le0$ and $h$ is nonzero then at least half its Fourier mass is in $B_{\sqrt2 k}$ and its squared unitary Fourier transform is bounded by $(2\pi)^{-n}|\{h\ne0\}|\|h\|_2^2$, giving $|\{h\ne0\}|\ge V_*$. But strong $L^2$ convergence to zero gives normalized gradient norms tending to one, contrary to the upper bound on $q$ after normalization.

Take a weakly $H^1$, strongly $L^2$ and almost everywhere convergent subsequence, still denoted by $h_i$, with limit $h$. The restrictions $h\,1_E$ and $h\,1_{\operatorname{int}K}$ extended by zero in the rest of $B$ belong to $H^1(B)$ separately. The first has locally zero Dirichlet trace on $\partial K$ in the sense
$$
           \chi h\,1_E\in H^1_0(E\cap B)
                       \qquad(\chi\in C^\infty_c(B)).
\tag{7}
$$
To see this without any regularity of $K$, put
$$
  m_N=N^{-1}\sum_{i=1}^N h_i,\qquad
  M_N=N^{-1}\max_{1\le i\le N}|h_i| .
$$
Then $\|M_N\|_{H^1}^2\le N^{-2}\sum_{i=1}^N\|h_i\|_{H^1}^2=O(1/N)$ by the Sobolev maximum rule. On $\partial K$ we have $|m_N|\le M_N$. The continuous functions
$$
     m_N\max(1-M_N/|m_N|,0),
$$
defined as zero when $m_N=0$, vanish on that boundary. They converge in $L^2$ to $h$ and are bounded in $H^1$ by the Lipschitz truncation formula. Each splits across $\partial K$ with zero extensions satisfying (7). Indeed one may first truncate the real and imaginary parts away from zero so that after multiplication by a cutoff the exterior part has compact support in the open exterior, and then remove the truncation in $H^1$. The interior piece has compact support in $B$. The norms of each piece are bounded by the original norm by gradient locality. Weak limits give the assertion. The pointwise limit is zero almost everywhere on $\partial K$.

The interior piece of $h$ is supported on a set of measure at most $s$ by Fatou's lemma and has nonnegative $q$. Hence, writing $h_E=h\,1_E$,
$$
          J(h_E,h_E)\le J(h,h)\le\liminf_i J(h_i,h_i).
\tag{8}
$$
Here the two gradients have disjoint supports up to null sets by locality, and the second inequality uses strong $L^2$ convergence.

Apply this argument to $u_i$. By (3) each point of $E$ has eventual values $a+t_i b$. The two other hypotheses follow from (1) and Section 1. Write $u$ for the **exterior piece only** of the limit, equal to $a$ on $E$ and zero elsewhere in $B$. Thus $J(u,u)\le0$ and (7) holds for $u$.

## 3. The sign and the second field

We verify
$$
       \Re J(u,e^{i\theta}u_i)\ge0\qquad(|\theta|\le\pi/6).
\tag{9}
$$
Here are all the hypotheses needed for [the positive-part argument in Section 3 of the crossing-wall proof](mixtures-with-crossing-walls.md). Use $E$ in place of its open set $O$. On a ball $V$ compactly contained in $\{u_i\ne0\}\cap B$ choose a constant $c$ with $\Re(\bar c\,\tau u_i/t_i)>0$ on its closure. The real function $w=\Re(\bar c u)$ satisfies Helmholtz in $E$ and has (7). On $\partial H_j\cap E\cap V$ we have $u=-t_j u_i/(t_i-t_j)$ by (3) and continuity from the local exterior. Hence $w<0$ there for late $j$.

Every component of $\{w>0\}$ in $E\cap V$ is therefore contained in all sufficiently late $E_j$, since it contains a fixed point outside $K$ and no such wall meets it. Its closure in $V$ cannot meet $\partial K$. Otherwise two such late fields would vanish there by Section 1 since $u_i\ne0$, whereas on the component they linearly determine $u_i$ by (3). This is precisely the closure condition (13) in the cited argument. Thus $(\Delta+k^2)w_+$ has no mass on $\partial K$ and $(\Delta+k^2)w_-$ is nonnegative there, giving (9) by localization in the constant phases $c$. That argument uses (7) for the truncation tests and does not differentiate $u$ at the limiting boundary.

Pass to the weak limit of $u_i$ in (9) at zero phase. Its interior piece pairs to zero with $u$ by locality. Together with (8) this gives $J(u,u)=0$. Therefore
$$
        v_i=(u_i-u)/t_i,\qquad
        |t_i|^2J(v_i,v_i)=-2\Re J(u,u_i)\le0.
\tag{10}
$$
The $v_i$ have collar value $g$ and are eventually equal to $b$ at each point of $E$. In $\operatorname{int}K$ their nonzero sets still have measure at most $s$. On $\partial K$ take the zero extension of $u$ literally, so that $v_i$ tends to zero almost everywhere there. The normalization proof of boundedness in Section 2 applies without continuity. For the splitting step, approximate $u$ in $H^1(B)$ by continuous functions $u^{(i)}$ vanishing near $K$ with error at most $|t_i|/i$ and the same outer collar value. This is possible by (7) applied with a cutoff equal to one near $K$, since $u$ is analytic away from $K$. Then $(u_i-u^{(i)})/t_i$ differs from $v_i$ in $H^1$ by at most $1/i$ and has boundary values $u_i/t_i$ on $\partial K$. These approximants satisfy precisely the disjoint boundary condition needed for the averaging argument. Thus the exterior piece $v=b\,1_E$ of the weak limit satisfies $J(v,v)\le0$.

By boundedness in (10) we have $\Re J(u,u_i)=O(|t_i|^2)$. Both signs of $\theta=\pi/6$ in (9) then give $J(u,u_i)=O(|t_i|^2)$ as a complex number. Consequently $J(u,v)=0$ by weak convergence of the quotients and locality against the interior piece. We obtain
$$
                     y_i=u+t_i v,\qquad J(y_i,y_i)\le0 .
\tag{11}
$$

## 4. Discarding the hidden part

By (3), almost everywhere we have the alternatives
$$
                    u_i=y_i,\qquad u_i=0,\qquad y_i=0.
$$
The exterior expression $a+t_i b$ is nontrivial on the connected $E$ by its incident term at infinity, so its zero set there has measure zero. On $\partial K$ the set where $u_i\ne0$ has measure tending to zero by Section 1 and finiteness of the measure of the compact set.

As in [the last energy argument of the crossing-wall proof](mixtures-with-crossing-walls.md), the function $z_i$ equal to $u_i$ where $y_i=0$ and zero elsewhere is in $H^1_0(B)$ and vanishes on the material of $H_i$. Indeed it is given by the Lipschitz expression $u_i\max(1-2|y_i|/|u_i|,0)$, with zero value at $u_i=0$. Testing the equation of $u_i$ and using gradient locality gives
$$
                           q(z_i,z_i)=q(u_i,z_i)=0 .
$$
But $|\{z_i\ne0\}|\le s+o(1)<V_*$ by the preceding paragraph and (1), so $z_i=0$ for late $i$. It follows from (11) that
$$
                 q(y_i-u_i,y_i-u_i)=J(y_i,y_i)\le0 .
$$
Here $y_i-u_i$ vanishes on the collar and is zero wherever $u_i\ne0$ up to null sets. Its nonzero set lies up to null sets in $\overline H_i\setminus K$, whose measure tends to zero by the first condition in (1) and continuity of volume from above. Thus $y_i=u_i$ for late $i$. The nonzero sets then agree almost everywhere with $E\cap B$ and with $E_i\cap B$ by analyticity in the respective connected exteriors. The late solids agree up to null sets and hence are identical by boundary regularity. This contradicts the chosen sequence.

We have proved finiteness in some neighborhood (1). A fixed solid satisfying (1) for arbitrarily small $\epsilon$ obeys $\partial K\subset\overline H\subset K$. If a point of $K$ were outside $\overline H$, a path in $E_H$ from there to infinity would cross $\partial K$, which is impossible. Thus $\overline H=K$. Shrinking $\epsilon$ eliminates all other members of the finite list. This proves the theorem.

**What worked and what remains.** The product (6) at one boundary point rules out simultaneous access by two nonvanishing fields, even for patches that shrink to a point. This permits the averaging and splitting argument without smoothness or a measure-zero assumption on $\partial K$. The interior volume bound prevents an independent field from carrying the energy in the hidden part. The proof still needs the connected access in (3), and does not rule out a fixed distinct pair agreeing at both waves.
