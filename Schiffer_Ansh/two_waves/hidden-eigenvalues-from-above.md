# A hidden eigenvalue must approach the measured frequency from above

Fix $k>0$, $n\ge2$, two distinct prescribed plane waves $P,Q$ at $k$ (possibly opposite), and a sound-soft obstacle $D$. A match $H$ satisfies
$$
       F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q)
                   \quad\text{for some }(\alpha,\beta)\ne(0,0),                 \tag{1}
$$
where $F$ denotes the full complex far field. The coefficients may change with $H$. We use closed, bounded, nonempty solids with $C^2$ boundaries and connected exteriors for $D,H$.

Let $K$ be the closure of a bounded nonempty **Lipschitz** open set $W$ with connected exterior $E$. Here $W=\operatorname{int}K$. The set $K$ need not be a match and need have no relation to $D$. Suppose distinct matches $H_i$ satisfy
$$
   \sup_{x\in H_i}\operatorname{dist}(x,K)\to0,\qquad
   \sup_{p\in\partial K}\operatorname{dist}(p,H_i)\to0.                       \tag{2}
$$
For example, take a Hausdorff limit of the solids and fill in its bounded complementary components when the resulting set is Lipschitz. Put $E_i=\mathbb R^n\setminus H_i$ and let $G_i$ be the unbounded component of $E\cap E_i$.

**Theorem.** The first Dirichlet eigenvalue **strictly above** $k^2$ on $W\cap E_i$ tends to $k^2$. In particular the hidden fluid must be nonempty for all large $i$. More generally, for every choice of open sets
$$
                W\cap E_i\ \subseteq\ O_i\
                      \subseteq\ E_i\setminus\overline{G_i},                    \tag{3}
$$
we have
$$
           \min\{\lambda-k^2:\lambda\in\sigma_D(O_i),\ \lambda>k^2\}
                       \longrightarrow 0.                                     \tag{4}
$$
Here $\sigma_D$ is the Dirichlet spectrum defined using $H^1_0(O_i)$, with the minimum of the empty set taken as infinity. The outer choice in (3) includes all fluid pockets disconnected from infinity by superposing $K$ and $H_i$. The sets are bounded uniformly by (2). No smoothness or convergence of the hidden fluid, volume bound or connectivity of multiple exteriors is needed.

Equivalently, fix any $\eta>0$. For a sufficiently small tolerance in the two distances (2), every match other than $K$ has an eigenvalue in $(k^2,k^2+\eta)$ for **each** choice (3). Indeed a fixed match with both distances zero satisfies $\partial K\subset H\subset K$ and hence $H=K$ by connectedness of its exterior. A sequence violating this assertion at tolerances tending to zero would therefore have a subsequence of distinct matches.

In particular no sequence (2) can leave all of $W$ free of material, even when $k^2$ is a multiple eigenvalue of $W$. The same is true for a fixed hidden open set $W\cap E_i$. This strengthens the [necessary resonance in a specified cavity](mixtures-and-large-hidden-cavities.md) in both the side of approach and the freedom to vary the cavity.

## 1. Exterior fields and the identities we use

Suppose along a subsequence that (3) holds and
$$
                     \sigma_D(O_i)\cap(k^2,k^2+\eta)=\varnothing                \tag{5}
$$
for some $\eta>0$. Use a ball $B$ enclosing all sets with a common outer collar and put $E_B=E\cap B$. After passing to a subsequence the [fixed-mixture finite list](one-equal-amplitude-measurement.md) allows distinct ratios. Interchange $P,Q$ if necessary and normalize the incidents to
$$
  I_0+t_i Q,\qquad I_0=P+z_*Q,\quad 0\ne t_i\to0,\quad
  t_i/|t_i|\to\tau,\qquad |\arg(t_i/\tau)|<\pi/12 .
$$
Let $u_i$ be the total field of $H_i$ for this input, extended by zero. On the outer collar $u_i=f+t_i g$ for the two reference totals $f,g$ of $D$ at $I_0,Q$ by Rellich's lemma.

On $E_B$ put $h_i=u_i1_{G_i}$ and $l_i=u_i-h_i$, and on $W$ put $m_i=u_i|_W$. These are $H^1$ functions on their respective domains. The interior edge of $G_i$ in $E$ lies on the native zero wall. Set
$$
 q_V(v,w)=\int_V(\nabla v\cdot\nabla\bar w-k^2v\bar w),\qquad
 J(v,w)=q_{E_B}(v,w)-\int_{\partial B}\partial_r v\,\bar w .
$$
The latter form is used for collar fields in the span of $f,g$ and is Hermitian by Green's identity for the single obstacle $D$. Write $q_V(v)=q_V(v,v)$ and $J(v)=J(v,v)$. Green's identity for $H_i$ and disjointness of the two exterior pieces give
$$
                       J(h_i)+q_{E_B}(l_i)+q_W(m_i)=0.                          \tag{6}
$$

We record precisely the facts used from [Sections 1–3 of the accessible-component proof](mixtures-with-inaccessible-fluid.md). These steps use (2) and the stated boundedness where indicated. They precede or are independent of any estimate on hidden energy.

* The fields $f,g$ continue to analytic $a,b$ on $E$. On $G_i$ we have $u_i=a+t_i b$. Every compact subset of $E$ is eventually contained in $G_i$ since it can be covered by finitely many balls joined to infinity by fixed paths. Two late fields determine $a,b$ by linear inversion along such paths. In particular $|E_B\setminus G_i|\to0$.
* If $p\in\partial K\cap\overline{G_i\cap G_j}$, $i\ne j$, then $u_i(p)u_j(p)=0$. This is equation (5) of that proof. Otherwise the two fields extend the pencil analytically to a ball about $p$ and late distinct ratios would give infinitely many different vanishing wall patches there, contradicting the analytic product argument in that section.
* If $h_i$ is bounded in $H^1(E_B)$ its weak limit is $a$ with zero trace on $\partial K$. The same trace conclusion holds for $b$ if $(h_i-a)/t_i$ is bounded and $a$ has zero trace. For the first statement one can average $N$ fields and decrease the modulus of the mean by the maximum individual modulus divided by $N$, clipping at zero. The modified mean tends to zero at every boundary point by the preceding simultaneous approach property. The adjustment tends to zero in $L^2$ and the functions stay bounded in $H^1$. For the second statement first replace $a$ in each numerator by a continuous approximant vanishing near $K$, to $H^1$ error $o(|t_i|)$, and apply the same argument.
* Once $a$ has zero trace, $J(a)=0$ by its equation and
$$
                         \Re J(a,h_i)\ge0.                                      \tag{7}
$$
  The sign is [equation (7) and its proof on the accessible side](mixtures-with-inaccessible-fluid.md). On $\partial G_j\cap G_i$ one has $a=-t_j u_i/(t_i-t_j)$. In a ball where $\Re(\bar c\,\tau u_i/t_i)>0$ the corresponding projection $\Re(\bar c a)$ is negative at these edges for late $j$. Its positive components cannot reach $\partial K$ there by the simultaneous approach property. Testing the positive and negative parts gives (7) on $G_i$ alone. In particular (7) is not an asserted sign against the inaccessible $l_i$.

## 2. Removing the lower modes, including equality

Let $\Pi_i$ be the $L^2(B)$ orthogonal projection onto the zero extensions of all Dirichlet modes of $O_i$ with eigenvalues at most $k^2$. These finite-dimensional spaces are well defined for arbitrary bounded open $O_i$ by compactness of the zero extensions in $L^2$ for bounded $H^1_0$ norm. Set
$$
                              p_i=\Pi_i u_i .
$$
The function $p_i$ is supported off $G_i$ up to null sets, vanishes in $H_i$, and is an admissible test in the equation for $u_i$ because $O_i\subset E_i$. Hence
$$
                      q_B(u_i,p_i)=0,\qquad q_B(p_i)\le0.
$$
With $L_i=l_i-p_i|_{E_B}$ and $M_i=m_i-p_i|_W$, (6) gives the crucial inequality
$$
                 J(h_i)+q_{E_B}(L_i)+q_W(M_i)=q_B(p_i)\le0.                   \tag{8}
$$
The cross term with $h_i$ vanishes by disjointness. No bound on the size of $p_i$ is needed.

Here is the compactness argument used twice below. Consider triples $(x_i,y_i,z_i)$ in $H^1(E_B)\times H^1(E_B)\times H^1(W)$ with the following properties.

1. The function $v_i$ equal to $x_i+y_i$ in $E_B$ and $z_i$ in $W$ is in $H^1(B)$, vanishes in $W\cap H_i$, and $\Pi_i(y_i1_{E_B}+z_i1_W)=0$.
2. On compact subsets of $E_B$, $x_i$ is eventually pointwise bounded and $y_i$ eventually zero. The collar coefficients of $x_i$ are bounded.
3. The sum $J(x_i)+q_{E_B}(y_i)+q_W(z_i)$ is bounded above.

**Claim.** Under (5) the triples have bounded product norm.

Otherwise pass to a subsequence with norms tending to infinity and divide all entries and $v_i$ by those norms, retaining the letters. The sum in property 3 now has upper limit at most zero and the collar coefficients tend to zero. Pass to weak $H^1$ and strong $L^2$ limits on the fixed Lipschitz domains and for the combined functions on $B$. The first two entries tend to zero in $L^2$ by property 2 and almost everywhere convergence along a subsequence. Consequently
$$
            \limsup_i q_W(z_i)\le0,\qquad v_i\longrightarrow w1_W
                                       \quad\text{in }L^2(B).                  \tag{9}
$$
The combined functions are bounded in $H^1(B)$, so $w\in H^1_0(W)$ by the Lipschitz zero-extension characterization. If $w=0$, all three gradient norms tend to zero by property 3 after normalization. This contradicts unit product norm.

We now exclude $w\ne0$. Choose Lipschitz cutoffs $0\le\chi_\epsilon\le1$ compactly supported in $W$, equal to one beyond distance $2\epsilon$ from the boundary and zero within distance $\epsilon$, with gradient bounded by $2/\epsilon$. Then
$$
 \|(1-\chi_\epsilon)w\|_{L^2(W)}+\|w\nabla\chi_\epsilon\|_{L^2(W)}
                                   \longrightarrow0 .                         \tag{10}
$$
For the second term, in a finite boundary graph cover integrate $w$ along vertical segments from its zero trace. The squared $L^2$ norm in the layer of thickness $2\epsilon$ is bounded by $C\epsilon^2$ times the squared gradient norm in a layer of thickness $C\epsilon$, by Cauchy–Schwarz and the Lipschitz bound. The latter gradient integral tends to zero.

Fix $\chi=\chi_\epsilon$, extended by zero. Then $\chi v_i\in H^1_0(O_i)$ in restriction. Indeed $v_i$ vanishes on the individual smooth solid inside $W$, and a cutoff in $W$ localizes its zero-trace approximation in $E_i$ to $W\cap E_i\subset O_i$. The spectral theorem and (5) give
$$
 q_B(\chi v_i)\ \ge\ \eta\|\chi v_i\|_2^2
             -(\eta+k^2)\|\Pi_i(\chi v_i)\|_2^2,\qquad
 \|\Pi_i(\chi v_i)\|_2\le\|(1-\chi)v_i\|_2+\|x_i\|_{L^2(E_B)}.                                  \tag{11}
$$
Here all norms without a domain are in $B$. The last inequality uses the orthogonality in property 1. The last summand tends to zero after normalization. By (9)–(10) the lower bound after first taking the lower limit in $i$ and then $\epsilon\downarrow0$ is $\eta\|w\|_{L^2(W)}^2$.

On the other hand expanding the gradient and using $\|\nabla z_i\|_{L^2(W)}\le1$ gives
$$
 q_B(\chi v_i)\le q_W(z_i)+2\|v_i\nabla\chi\|_2+\|v_i\nabla\chi\|_2^2
                           + k^2\int_W(1-\chi^2)|z_i|^2 .
$$
For fixed $\epsilon$ the errors converge by strong $L^2$ convergence. Then they tend to zero by (10), so (9) gives an upper bound of zero. This proves the claim. In particular neither convergence of eigenspaces on changing open sets nor an exchange of the two limits is required.

## 3. Recovering both exterior fields

Apply the claim to $(h_i,L_i,M_i)$ using (8). The combined function is $u_i-p_i$. The orthogonality in property 1 holds since $h_i$ vanishes on $O_i$. On each compact subset of $E_B$ the projected modes vanish eventually since $G_i$ eventually contains the subset. Hence $h_i$ is bounded, $a$ has zero trace and (7) holds. Denote the zero extension of $a$ through $K$ by $a^0$. It belongs to $H^1(B)$.

Apply the claim again, now to
$$
             \left(\frac{h_i-a}{t_i},\,\frac{L_i}{t_i},\,\frac{M_i}{t_i}\right).
$$
The combined function is $(u_i-p_i-a^0)/t_i$. It vanishes on $W\cap H_i$, and the last two entries retain the required orthogonality. This is why property 1 imposed neither global orthogonality of the combined function nor vanishing on the part of $H_i$ outside $W$. On compact subsets of $E_B$ the first entry is eventually $b$. The sum in property 3 is
$$
                  \frac{q_B(p_i)-2\Re J(a,h_i)}{|t_i|^2}\le0                  \tag{12}
$$
by (7), (8) and $J(a)=0$. Thus $b$ too has zero trace. The subtraction of $p_i$ has only been used to obtain bounds. Both trace arguments use the original $h_i$.

For each $i$ the field $r_i=a+t_i b$ now solves Helmholtz throughout $E$ with zero Dirichlet trace. It agrees with $h_i$ in $G_i$. The function $r_i-h_i$ belongs to $H^1_0(E_B)$, since it vanishes on the outer collar and is bounded in modulus by $|r_i|$ with zero trace on $\partial K$. Pointwise it is zero or $r_i$, so locality of gradients and testing the equation of $r_i$ yield
$$
              q_{E_B}(r_i-h_i)=q_{E_B}(r_i,r_i-h_i)=0.
$$
Its nonzero set has volume at most $|E_B\setminus G_i|\to0$. Thus $r_i=h_i$ for all sufficiently large $i$. Otherwise normalization to unit $L^2$ norm bounds its gradient norm by $k$ and compactness gives a unit limit on a set of zero measure.

The analytic $r_i$ is nontrivial in $E$ by its incident term. It cannot vanish on an open set. As $h_i$ vanishes inside $H_i$, regularity of that solid gives $H_i\subset K$ for late $i$. Now $G_i=E$ and $u_i=r_i$ throughout $E$. In particular $K$ and $H_i$ have equal far fields for $I_0+t_i Q$, by the zero trace and exterior uniqueness. This contradicts (2) by the [uniform gap for contained obstacles](uniform-gap-for-contained-obstacles.md) applied to **$K$ itself** as reference. At most one of the distinct $H_i$ can equal $K$. This proves (4).

## 4. A consequence for a specified cavity

Suppose a nonempty bounded Lipschitz open $A\subset W$ satisfies
$$
 \text{each compact subset of }A\text{ is eventually in }E_i,\qquad
                     |(W\setminus A)\cap E_i|\to0 .
$$
Write $N$ for the number of eigenvalues of $A$ at most $k^2$, counted with multiplicity. Then $N\ge1$ and, for **all** choices (3),
$$
                  \lambda_N(A)=k^2,\qquad
                  \lambda_N(O_i)>k^2\quad\text{eventually},\qquad
                  \lambda_N(O_i)\to k^2 .                                     \tag{13}
$$

Indeed the ordered Dirichlet eigenvalues converge at each fixed index to those of $A$. Compactly supported smooth approximants in $A$ give the upper bounds by the minimum principle. For the lower bounds take the first finitely many orthonormal eigenfunctions, extended by zero to $B$. They have bounded $H^1_0(B)$ norms and converge strongly in $L^2$ along a subsequence. Their limits are supported in $\overline A$ since the excess volume tends to zero, including $|E_B\setminus G_i|\to0$, and belong to $H^1_0(A)$ by Lipschitz regularity. Apply weak lower semicontinuity to all linear combinations and use the minimum principle. In particular $\lambda_{N+1}(O_i)$ stays a positive distance above $k^2$. Equation (4) forces a mode at or below index $N$ to approach $k^2$ from above, proving (13). This also excludes any sequence with $A\subset O_i$ for infinitely many $i$ under these hypotheses by domain monotonicity.

**What worked.** Subtracting all modes through $k^2$ lowers the energy because the physical field pairs to zero with every such mode. Localizing the possible remaining concentration inside $W$ detects the gap just above $k^2$. Exact resonances can be removed in the same projection. The boundary-gap theorem then excludes the contained obstacles without estimating the size of the removed coefficients.

**Where this stops.** Interior eigenvalues can approach a prescribed number from above geometrically, for example in expanding copies of a resonant cavity. This calculation alone does not construct matching exterior data. The theorem concerns accumulating families and therefore still permits an isolated pair that matches both waves.

[Checks](check_eigenvalues_from_above.py) test the projection signs, the localization estimate and the direction of approach at a double eigenvalue.
