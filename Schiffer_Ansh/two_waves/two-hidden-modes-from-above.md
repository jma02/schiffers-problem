# Two hidden modes from above and the size of their coefficients

Use the notation of [the one-sided eigenvalue theorem](hidden-eigenvalues-from-above.md). At fixed $k>0$ and fixed distinct plane waves $P,Q$, suppose different sound-soft obstacles $H_i$ match the reference $D$ for inputs
$$
                    I_i=\alpha_iP+\beta_iQ,\qquad
                    |\alpha_i|^2+|\beta_i|^2=1.
$$
Let $u_i$ be the total field for $H_i$, extended by zero. All these obstacles are bounded $C^2$ solids with connected exteriors. Let $K=\overline W$ be a bounded Lipschitz solid with connected exterior $E$, where $W=\operatorname{int}K$. Assume
$$
 \sup_{H_i}\operatorname{dist}(\cdot,K)\to0,\qquad
                    \sup_{\partial K}\operatorname{dist}(\cdot,H_i)\to0 .       \tag{1}
$$
Here we additionally assume that every nonempty relatively open part of $\partial K$ contains a real analytic open patch. For example this includes a polytope with Lipschitz boundary. Set $E_i=\mathbb R^n\setminus H_i$ and let $G_i$ be the unbounded component of $E\cap E_i$. Choose any open
$$
                     W\cap E_i\subseteq O_i\subseteq E_i\setminus\overline{G_i}.
$$
Take a common large ball $B$ with an outer collar free of all the solids. On real $L^2(B)$ let $\Pi_i^-$ and $\Pi_i^+(\eta)$ denote orthogonal projections onto the Dirichlet modes of $O_i$ in the respective intervals
$$
                          (0,k^2],\qquad(k^2,k^2+\eta),\quad\eta>0 ,
$$
using zero extensions. Norms with subscript 2 are in $L^2(B)$.

**Theorem.** For each fixed $\eta>0$ there are at least **two** eigenvalues counted with multiplicity in $(k^2,k^2+\eta)$ for all large $i$. More precisely, for *every* choice of complex phases $|c_i|=1$ write
$$
             U_i=\Re(c_i u_i),\qquad R_i=U_i-\Pi_i^-U_i,\qquad
                         M_i=\|R_i\|_2 .
$$
Then
$$
\begin{aligned}
 M_i&\longrightarrow\infty,\\
 \frac{\|\Pi_i^+(\eta)U_i\|_2}{M_i}&\longrightarrow1,\qquad
 \frac{\|R_i-\Pi_i^+(\eta)U_i\|_{H^1(B)}}{M_i}\longrightarrow0 .               \tag{2}
\end{aligned}
$$
In particular the smaller singular value of the two-column real matrix formed by projecting $\Re u_i,\Im u_i$ onto the modes in the upper interval tends to infinity. Indeed unit real combinations are exactly the $U_i$, so one can choose a minimizing combination at each index. This proves the eigenvalue count. The assertion allows the phases to depend on the obstacles and on the interval. It gives no upper bound on the coefficients removed by $\Pi_i^-$.

## 1. Every real projection grows on the accessible side

We first show
$$
                      \|U_i\|_{H^1(G_i\cap B)}\longrightarrow\infty .          \tag{3}
$$
Suppose a subsequence is bounded. By the [finite list for a fixed mixture](one-equal-amplitude-measurement.md), pass to distinct ratios. After subselection and exchanging $P,Q$ if needed, write $I_i=\alpha_i(I_0+t_iQ)$ where $I_0=P+z_*Q$, $t_i\to0$ are nonzero and $|\alpha_i|$ stays bounded away from zero. Replace $u_i$ temporarily by $\widetilde u_i=u_i/\alpha_i$. On $E$ the reference collar fields at $I_0,Q$ continue to $a,b$ with $\widetilde u_i=a+t_i b$ on $G_i$ as in [Section 1 of the one-sided theorem](hidden-eigenvalues-from-above.md). After adjusting the phases and taking a subsequence we therefore have
$$
    \|\Re(e_i\widetilde u_i)1_{G_i}\|_{H^1(E\cap B)}\le C,\qquad
                   |e_i|=1,\qquad e_i\longrightarrow e .
$$
Clipping to $G_i$ is valid because the relative edge in $E$ lies on the native zero wall.

The argument of [Sections 1–3 of the simple-eigenvalue proof](a-simple-cavity-eigenvalue-is-insufficient.md) now applies **starting at the bounded clipped real fields**. We detail this implication since the present domains need not have a specified limiting cavity.

* The weak limit $v=\Re(ea)$ has zero trace on $\partial K$ by simultaneous access and the clipped-mean argument. This works for changing phases. The limit is nontrivial by real independence of the total field at $I_0$, including opposite incidences.
* If $\widetilde u_i$ were nonzero at $p\in\overline{G_i}\cap\partial K$, choose a graph neighborhood in $E_i$ with this field nonzero. Its exterior side is in $G_i$. Take an analytic patch there on which the normal derivative of $v$ is nonzero after shrinking. The zero Dirichlet condition extends $v$ analytically through it.
* For late $j$ the first exit from $G_j$ on each line descending from a fixed exterior slice towards that patch, stopping at $\partial K$ if necessary, lies on the graph
$$
                 v-\Re(e\gamma_j\widetilde u_i)=0,\qquad
                              \gamma_j=-t_j/(t_i-t_j).
$$
  Indeed $\widetilde u_j$ vanishes at the exit, by its wall condition or by simultaneous access at $\partial K$. The expression is $\Re(e\,t_i\widetilde u_j/(t_i-t_j))$ above the exit. By the analytic implicit function theorem these graphs converge to the old patch with uniform complex neighborhoods. There is a uniform thickness of fluid above them.
* The [uniform analytic continuation estimate in Section 2](a-simple-cavity-eigenvalue-is-insufficient.md) thus extends $\widetilde u_j$ through the limiting patch for a sufficiently late $j$, independently of its norm. Together with $\widetilde u_i$ this continues $a,b$ across a point where $a+t_i b$ is nonzero. This contradicts the [analytic product argument at the limiting wall](mixtures-with-inaccessible-fluid.md). In that argument a fixed nonzero member of the continued pencil is enough to make the polynomial nontrivial.

Consequently $\widetilde u_i=0$ on $\overline{G_i}\cap\partial K$ for every retained $i$. As in [Section 4 of the simple-eigenvalue proof](a-simple-cavity-eigenvalue-is-insufficient.md), the full complex clipped fields $h_i=\widetilde u_i1_{G_i}$ on $E\cap B$ now have zero inner trace and $J(h_i)=0$, where $J$ is the energy minus the outer boundary pairing. Compactness and eventual pointwise boundedness give bounded $H^1$ norms (normalize by any diverging norms to get a contradiction). Their weak limit $a$ has zero trace. Testing its equation gives $J(a,h_i)=J(a)=0$, hence also $J((h_i-a)/t_i)=0$. The same argument gives $b$ with zero trace. The difference $a+t_i b-h_i$ has zero trace, zero energy and support of vanishing volume, so is zero for late $i$ by the [argument in Section 3](hidden-eigenvalues-from-above.md). This gives $H_i\subset K$ and $F_{H_i}(I_i)=F_K(I_i)$. Now (1) contradicts the [uniform gap for contained obstacles](uniform-gap-for-contained-obstacles.md). This proves (3).

## 2. Where the growing part of the field is located

Return to the original normalization. Put $q(v,w)=\int_B(\nabla v\cdot\nabla w-k^2vw)$ and $q(v)=q(v,v)$ for real fields. Green's formula gives $q(U_i)=O(1)$ since the fields on the outer collar are real projections of a fixed bounded family by the data equality. For every $\phi\in H^1_0(O_i)$ extended by zero we have $q(U_i,\phi)=0$. Thus
$$
                     q(R_i)=q(U_i)+q(\Pi_i^- U_i)\le C.                        \tag{4}
$$
As $R_i=U_i$ on $G_i$, (3) gives $\|R_i\|_{H^1(B)}\to\infty$. Now (4) forces $M_i\to\infty$.

Write $z_i=R_i/M_i$. Then $\|z_i\|_2=1$, $\limsup q(z_i)\le0$ and the $H^1$ norms are bounded. On any subsequence pass further to weak $H^1$ and strong $L^2$ convergence to $w$. On compact subsets of $E\cap B$ the fields $U_i$ are uniformly bounded along a further subsequence by the continuation formula of Section 1, and the projected modes vanish there eventually. Hence $w=0$ on $E\cap B$ and $w|_W\in H^1_0(W)$.

Use the cutoffs $\chi=\chi_\epsilon$ of [equation (10) of the one-sided theorem](hidden-eigenvalues-from-above.md). Then $\chi z_i\in H^1_0(O_i)$ after restriction, and
$$
  \lim_{\epsilon\downarrow0}\limsup_i\|(1-\chi)z_i\|_2=0,\qquad
  \lim_{\epsilon\downarrow0}\limsup_i\|z_i\nabla\chi\|_2=0.
$$
Expanding the gradient gives $\limsup_{\epsilon\downarrow0}\limsup_i q(\chi z_i)\le0$, since the discarded gradient term is nonpositive and the other errors vanish by these estimates. As $\Pi_i^- z_i=0$ we have $\|\Pi_i^-(\chi z_i)\|_2\le\|(1-\chi)z_i\|_2$. Let $T_i$ be the projection onto the remaining modes with $\lambda\ge k^2+\eta$. The spectral estimate
$$
        \eta\|T_i(\chi z_i)\|_2^2
                     \le q(\chi z_i)+k^2\|\Pi_i^-(\chi z_i)\|_2^2
$$
shows that this remaining part tends to zero in the same successive limits. The three bands exhaust $\chi z_i$ in $L^2(O_i)$. By the contraction property of the upper-band projection,
$$
               d_i=\Pi_i^+(\eta)z_i,\qquad \|z_i-d_i\|_2\longrightarrow0 .
$$
This holds on the original sequence since every subsequence has such a further subsequence.

Finally $0\le q(d_i)\to0$. Indeed apply the last conclusion also with any smaller fixed $\delta\in(0,\eta)$, obtaining
$$
        q(d_i)\le\delta\|d_i\|_2^2+
                        \eta\|d_i-\Pi_i^+(\delta)z_i\|_2^2 .
$$
First take the upper limit and then send $\delta$ to zero. Since $q(U_i,d_i)=0$ by testing and $q(\Pi_i^-U_i,d_i)=0$ by eigenfunction orthogonality, $q(z_i,d_i)=0$. Therefore
$$
     \|\nabla(z_i-d_i)\|_2^2=q(z_i)+q(d_i)+k^2\|z_i-d_i\|_2^2\longrightarrow0
$$
by the upper bound in (4) after normalization. This proves (2).

**Consequence for a specified cavity.** In the setting of [Section 4 of the one-sided theorem](hidden-eigenvalues-from-above.md), let $N$ count the eigenvalues of $A$ at most $k^2$. Then $N\ge2$ and
$$
 \lambda_{N-1}(A)=\lambda_N(A)=k^2,\qquad
         k^2<\lambda_{N-1}(O_i)\le\lambda_N(O_i)\longrightarrow k^2
$$
for all sufficiently large indices in the inequalities. Indeed the eigenvalues converge at every fixed index and the next one stays separated. This specifies the side of approach for two modes even if other modes at the same limiting eigenvalue come from below.

**What worked.** A bounded real projection on the accessible side would force exact containment. Removing the lower modes does not change this part of the field. After normalization the upper interval captures the whole remaining field in energy as well as in squared amplitude.

**Where this stops.** Dense analytic patches are used to extend a real field through the limit. The proof does not prohibit several nearly resonant modes above $k^2$. It also does not exclude a single isolated match for both prescribed waves.

[Checks](check_two_hidden_modes.py) test the two real columns, the energy identities and the failure of a rank-one upper band to control every phase.
