# A simple cavity eigenvalue is insufficient

Fix a bounded $C^2$ sound-soft obstacle $D$ with connected exterior, $k>0$, and two distinct unit directions $d_1,d_2$ in $\mathbb R^n$, $n\ge2$. They may be opposite. Write $P=e^{ikd_1\cdot x}$ and $Q=e^{ikd_2\cdot x}$. We consider bounded $C^2$ sound-soft solids $H$ with connected exteriors for which
$$
              F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q)
                        \quad\text{for some }(\alpha,\beta)\ne(0,0).
$$
Here $F$ denotes the full complex far field. We use closed solids. The coefficients can vary between comparisons.

Let $K$ be the closure of a bounded Lipschitz open set $W=\operatorname{int}K$ with connected exterior $E$. Suppose real analytic open patches are dense in $\partial K$, meaning that every relatively open nonempty part contains such a patch. Let $O\subset W$ be a nonempty Lipschitz open set, allowing $O=W$.

**Theorem.** Suppose a sequence of matches satisfies
$$
 \begin{aligned}
 &\sup_{x\in H_i}\operatorname{dist}(x,K)\to0,\qquad
        \sup_{x\in\partial K}\operatorname{dist}(x,H_i)\to0,\\
 &\text{every compact subset of }O\text{ is eventually in }E_i,
          \qquad |(K\setminus O)\cap E_i|\to0,\qquad
                 E_i=\mathbb R^n\setminus H_i.                       \tag{1}
 \end{aligned}
$$
Then the real Dirichlet eigenspace of $O$ at $k^2$ has dimension at least **two**. In particular, if $W$ is connected and the $H_i$ converge in Hausdorff distance to $\partial K$, then $k^2$ must be a multiple Dirichlet eigenvalue on $W$. For this last type of convergence, if $H_i\subset K$ for all $i$, no sequence exists at **any** $k$, even without the dense analytic patch assumption.

The [earlier cavity result](mixtures-and-large-hidden-cavities.md) requires an eigenvalue without specifying its multiplicity. The improvement is relevant even at high frequencies. For a rectangle with squared side ratio irrational, for example, the separated Dirichlet eigenvalues are simple by comparing the two integer squares. Thus no sequence of matches approaches its boundary, at any positive frequency. The faces can be used despite the corners. A proof for smooth analytic walls alone would not give this example.

## 1. What one bounded real component gives

Suppose the eigenspace in $O$ has dimension at most one. Use the notation of [Sections 1–2 of the cavity argument](mixtures-and-large-hidden-cavities.md). We recall the needed facts from [the proof with inaccessible fluid](mixtures-with-inaccessible-fluid.md). Pass to distinct obstacles and distinct ratios, possible by (1) and the finite list at each ratio. Normalize to inputs $I_0+t_i Q$ with $I_0=P+z_* Q$, $0\ne t_i\to0$, after interchanging directions if necessary. Let $u_i$ be the total fields extended by zero and $B$ a large common ball. Use
$$
            E_B=E\cap B,\quad G_i=\text{unbounded component of }E\cap E_i,
                     \qquad h_i=u_i1_{G_i}\quad\text{on } E_B .
$$
The reference fields for $I_0,Q$ continue analytically to $a,b$ on $E$. We have $u_i=a+t_i b$ on $G_i$, and each compact subset of $E$ is eventually in $G_i$. The fields $h_i$ belong to $H^1(E_B)$. Two facts relying only on the first line of (1) are important.

1. At $p\in\partial K\cap\overline{G_i\cap G_j}$, $i\ne j$, one has $u_i(p)u_j(p)=0$. This is the simultaneous access assertion (5) of the inaccessible-fluid proof.
2. If $a,b$ both extend analytically from the exterior to a ball about $p\in\partial K$ and $a+t_i b$ is nonzero at $p$ for some $i$, there is a contradiction. Indeed on the ball the scalar formed from the minors of $b\nabla a-a\nabla b$ and its conjugate is nontrivial by the [rank calculation](one-equal-amplitude-measurement.md). Infinitely many shrinking wall patches would lie in its zero set and the respective zeros of $a+t_j b$, by taking a segment from an exterior point to the first wall of a sufficiently late obstacle. The polynomial product in [Section 2 of the inaccessible-fluid proof](mixtures-with-inaccessible-fluid.md) then vanishes for infinitely many $t_j$ and is nonzero for $t_i$. Here it suffices that the ball have a connected exterior side at $p$, as in a small Lipschitz graph chart.

Choose complex scalars $c_i$ of modulus one so that $\Re(c_i u_i)$ is $L^2(O)$-orthogonal to the real eigenspace at $k^2$. For a single real eigenfunction $\phi$, this just asks that $c_i\int_O u_i\phi$ be purely imaginary. Pass to $c_i\to c$. We claim that
$$
                   \|\Re(c_i u_i)\|_{H^1(B)}\le C.                    \tag{2}
$$
Otherwise normalize a subsequence by its diverging norms and take a weak $H^1$, strong $L^2$ limit. It vanishes on $E_B$ by the eventual formula $a+t_i b$ at each point there, and vanishes on $W\setminus O$ by (1) and strong $L^2$ convergence. It solves Helmholtz in $O$ by testing on compact subsets. The zero-extension characterization on Lipschitz domains puts its restriction in $H^1_0(O)$. By the chosen orthogonality it vanishes there too. On the other hand Green's formula for each real field gives
$$
              \int_B (|\nabla\Re(c_i u_i)|^2-k^2|\Re(c_i u_i)|^2)
                  =\int_{\partial B}\partial_r\Re(c_i u_i)\Re(c_i u_i),
$$
whose right side stays bounded by the common collar formulas. After normalization the gradient norms must tend to zero, a contradiction.

The restrictions $\Re(c_i h_i)$ are therefore bounded in $H^1(E_B)$, since clipping to $G_i$ just restricts their gradients. They have weak limit
$$
                              v=\Re(ca).
$$
It has zero trace on $\partial K$ by the mean and maximum argument of [Section 2 of the inaccessible-fluid proof](mixtures-with-inaccessible-fluid.md). That argument applies to the rotated real parts because at most one of any fixed finite number of clipped values can have a nonzero limit along one approach sequence, by fact 1. Thus $v$ is analytic through every analytic patch by analytic Dirichlet regularity, also proved locally in Section 2 below.

We record an elementary independence fact. For **any** nontrivial mixture of the two plane waves the real and imaginary parts of its total field are linearly independent on every fluid open set of the connected exterior. Otherwise a constant phase makes the field purely imaginary everywhere. The real incident sum then decays at infinity and hence vanishes identically by averaging the squared modulus of the finite exponential sum on expanding balls. The scattered wave would be purely imaginary, so both outgoing and incoming and thus zero by Rellich uniqueness. But the incident sum cannot vanish on the whole obstacle wall. With both coefficients nonzero its zeros, if present, are parallel hyperplanes at discrete levels of $(d_1-d_2)\cdot x$. An entire compact connected boundary component cannot lie in one hyperplane, since its inclusion would be open there by local graph coordinates. This proves independence, including for opposite directions. In particular $v$ is nontrivial on $E$.

## 2. A common radius for analytic boundary continuation

We give details of the local estimate because a different positive radius for each obstacle would not suffice. Suppose a graph $x_n=\psi(x')$ on a fixed box has a bounded holomorphic extension to a fixed complex neighborhood, with a common bound for a family of graphs. A Helmholtz solution on a fixed thickness above it with zero trace on it extends real analytically across its middle patch by a uniform positive distance. Its size on continuation may depend on the solution.

Flatten by $s=x_n-\psi(x')$. In a fixed half-box the transformed solution $V$ satisfies
$$
       \operatorname{div}(A\nabla V)+k^2 V=0,\qquad
        A=\begin{pmatrix}I&-\nabla'\psi\\
                  -(\nabla'\psi)^t&1+|\nabla'\psi|^2\end{pmatrix}.
$$
Here the top right column is the tangential gradient and the analytic extension of the last entry uses sums of squares. The matrix is uniformly elliptic on real arguments and $\|\partial'^\gamma A\|\le C^{1+|\gamma|}|\gamma|!$ by Cauchy's estimates on a smaller box. For any integer $N\ge1$ shrink the half-box to half size in $N$ equal steps, keeping the same flat base. Write $M_j$ for the maximum $L^2$ norm of $\nabla\partial'^\alpha V$, $|\alpha|=j$, on the $j$th box. Then
$$
         M_j\le C N M_{j-1}
             +C\sum_{\ell=1}^j\binom j\ell C^\ell\ell!\,M_{j-\ell},
                         \qquad 1\le j\le N.                         \tag{3}
$$
Indeed, for $\operatorname{div}(A\nabla w)+k^2w=\operatorname{div}F$ with zero flat trace, testing against a cutoff squared times $\bar w$ and absorbing half the gradient gives the interior gradient bound $C(N\|w\|_2+\|F\|_2)$ on the next box. The cutoff gradient is $O(N)$ and the cutoff may touch the flat base. Apply this to tangential derivatives, whose commutator terms come from the product rule. Their binomial weights at order $\ell$ sum to $\binom j\ell$. To justify differentiation for a weak solution, take tangential difference quotients successively on slightly smaller half-boxes. The first quotient has bounded $L^2$ norm by the first derivatives, and its right hand side is a bounded coefficient difference quotient times a translated gradient. At later steps the differentiated right hand side involves only previously controlled gradient orders. This gives local $H^1$ regularity of each tangential derivative with zero flat trace before applying (3).

Since $\binom j\ell\ell!\le N^\ell$, induction gives $M_j\le (C_1 N)^j M_0$ by choosing $C_1$ sufficiently large in the geometric sum. At $j=N$, $N^N\le e^N N!$ gives factorial estimates for all tangential derivatives and their first normal derivatives on the fixed smaller box.

Solve the equation for $\partial_s^2 V$. Its right hand side is a finite sum of terms $a_\beta(x')\partial^\beta V$ with $|\beta|\le2$, $\beta_n\le1$, and analytic coefficients with the same kind of factorial estimates, since $1+|\nabla'\psi|^2\ge1$ and the complex neighborhood can be decreased uniformly. For total order $m$ with $q$ normal derivatives the $L^2$ norm is bounded by
$$
                   C_2^{m+1} C_3^q m!\,\|V\|_{H^1}
$$
using the original half-box norm. Indeed for $q\ge2$ differentiate this solved equation $q-2$ times normally and $m-q$ times tangentially. Terms with $\ell$ derivatives on a coefficient involve at most $q-1$ normal derivatives and total order at most $m-\ell$ on $V$. Their factorial cost is bounded using $\binom{m-q}{\ell}\ell!(m-\ell)!\le m!$. First choose $C_2$ large enough for the base estimates and the geometric sum over $\ell$, then $C_3$ to absorb the fixed sum of terms. This proves the bound by induction on $q$.

Sobolev embedding on this fixed half-box, using a fixed number of additional derivatives, yields supremum bounds $C_4^{m+1}m!\|V\|_{H^1}$ including the flat base. Taylor's formula gives convergence and equality on the fluid side with radius independent of the solution norm. These power series extend across the base and agree on overlaps by uniqueness. Returning through the analytic coordinates proves the claimed uniform continuation.

## 3. No nonzero value can get through the limiting wall

We show that for every fixed $i$
$$
                   p\in\partial K\cap\overline{G_i}
                          \quad\Longrightarrow\quad u_i(p)=0 .       \tag{4}
$$
Suppose instead $u_i(p)\ne0$. A small graph neighborhood of $p$ is contained in $E_i$ with $u_i$ nonzero, and its connected exterior side is in $G_i$ since $p\in\overline{G_i}$. Choose an analytic patch there. The real solution $v$ from Section 1 vanishes on this patch and has nonzero normal derivative somewhere on it, by Cauchy uniqueness and nontriviality. Use local coordinates at such a point with the exterior above $x_n=\psi(x')$ and $\partial_n v$ bounded away from zero in a fixed box. Here $v$ and $u_i$ are analytic on the whole box.

For large $j\ne i$ let
$$
               \gamma_j=-t_j/(t_i-t_j),\qquad
                    v_j=v-\Re(c\gamma_j u_i).
$$
The zero surface of $v_j$ in a smaller box is one analytic graph $x_n=\psi_j(x')$ converging to $\psi$. The complex extensions of the graphs have uniform domains and bounds by the analytic implicit function theorem with the real and imaginary parts of $\gamma_j$ as parameters.

We claim these are actual zero graphs for $u_j$, on or above $\partial K$, with a common fluid thickness above them. Take a horizontal top slice in the box compactly inside $E$ over a smaller closed base. It lies in $G_j$ for all large $j$. On each vertical line descend from it to the first exit from $G_j$, stopping at the limiting wall if there is no earlier exit.

* If the exit occurs above the wall, it is on $\partial H_j$ and $u_j=0$ there.
* If the segment reaches the wall, its endpoint lies in $\overline{G_i\cap G_j}$ and $u_j=0$ by fact 1 since $u_i\ne0$.

Above either endpoint we have $u_j=a+t_j b$, $u_i=a+t_i b$, so
$$
                    v_j=\Re\!\left(c\,\frac{t_i}{t_i-t_j}u_j\right).
$$
By continuity $v_j$ vanishes at the endpoint. The unique graph of $v_j=0$ identifies that endpoint exactly. This proves the claim, including when the graph touches the limiting wall. After reducing the base once, the thickness is uniform by convergence of the graphs and the fixed top slice.

Apply Section 2 to $u_j$ above these graphs. For one sufficiently large $j$ the analytic continuation crosses the limiting wall near the chosen point because its radius is uniform. Together with $u_i$ this continues $a,b$ there, by solving the same two linear equations from the open fluid above the graphs. The extensions agree with $a,b$ on the connected exterior side by analyticity. But $a+t_i b=u_i$ is nonzero there and at the central wall point. This contradicts fact 2. Thus (4) holds.

## 4. Two eigenfunctions in the cavity

By (4) each $h_i$ is continuous with zero trace on the limiting wall. It is zero also on $\partial G_i\cap E$. Consequently, with a compact cutoff in $B$, its restriction to $G_i$ belongs to $H^1_0(G_i\cap B)$ by truncation away from zero. This gives
$$
   J(h_i,h_i)=0,\qquad
   J(x,y)=\int_{E_B}(\nabla x\cdot\nabla\bar y-k^2x\bar y)
                          -\int_{\partial B}\partial_r x\,\bar y .    \tag{5}
$$
Indeed test on $G_i$ using a cutoff times $h_i$ and integrate by parts on the outer collar. The form is Hermitian on the collar data spanned by the two reference fields, by Green's formula for $D$.

The $h_i$ are bounded in $H^1(E_B)$. Otherwise normalize by their diverging norms. Compactness and eventual pointwise equality with $a+t_i b$ give strong convergence to zero in $L^2$ on a subsequence, and then (5) forces the normalized gradient norms to tend to zero too. The weak limit $a$ thus has zero trace on $\partial K$. Since $a$ solves Helmholtz in $E$, testing with a cutoff and using the collar gives $J(a,h_i)=J(a,a)=0$. Thus $J((h_i-a)/t_i,(h_i-a)/t_i)=0$. These quotients equal $b$ eventually on each compact subset of $E_B$ and have fixed outer data. The same argument gives a weak limit $b$ with zero trace on $\partial K$.

Let $r_i=a+t_i b$. As in [Section 3 of the cavity proof](mixtures-and-large-hidden-cavities.md), $r_i-h_i\in H^1_0(E_B)$ and equals either zero or $r_i$ almost everywhere. Test the equation of $r_i$ with it. Equality of the squared gradient norm with $k^2$ times the squared norm forces $r_i=h_i$ for late $i$, since $|E_B\setminus G_i|\to0$. Indeed if the difference were nonzero, normalization to $L^2$ norm one gives bounded gradients but no strongly convergent subsequence on supports of vanishing measure. The nontrivial analytic $r_i$ cannot vanish on an open set of $E$. Thus $H_i\subset K$ by regularity of the solids. The physical field $u_i$ has zero trace on $\partial K$ and coincides with $r_i$ throughout $E$ within $B$.

Now $u_i|_W\in H^1_0(W)$, and its restriction to $W\cap E_i$ has zero Dirichlet trace there in the $H^1_0$ sense, by continuity and truncation. The real and imaginary parts are independent on a fixed ball compactly contained in $O$ for all late $i$, by (1) and the independence argument of Section 1. Take real linear combinations that are orthonormal in $L^2(W)$, retaining zero extensions to $W$ through the solids. Each squared gradient norm is $k^2$ by testing in $W\cap E_i$. Take a subsequence weakly converging in $H^1_0(W)$ and strongly in $L^2(W)$ for both combinations. Both limits vanish off $O$ by (1) and strong convergence. Their restrictions belong to $H^1_0(O)$ and solve Helmholtz there by compactly supported tests. They remain orthonormal. This contradicts multiplicity at most one and proves the first assertion.

## 5. Approaching the boundary from inside

Suppose $W$ is connected, $H_i\subset K$ and the solids converge to $\partial K$ in Hausdorff distance. We can use (1) with $O=W$. Here $G_i=E$ for every $i$. At each point of $\partial K$ at most one $u_i$ is nonzero by fact 1. Since $u_i=a+t_i b$ on $E$ for every $i$, each $u_i$ is a fixed linear combination of any two others there. Continuity then forces all boundary values to be zero. No analytic regularity of the limiting wall is needed.

Thus $k^2$ is a Dirichlet eigenvalue of $W_i=W\setminus H_i$ for all late $i$, as in Section 4. Write $\lambda_j$ for Dirichlet eigenvalues repeated with multiplicity in nondecreasing order. For each fixed $j$,
$$
                     \lambda_j(W_i)>\lambda_j(W),\qquad
                     \lambda_j(W_i)\to\lambda_j(W).                 \tag{6}
$$
For strictness extend the first $j$ eigenfunctions of $W_i$ by zero and take a nonzero combination orthogonal to the first $j-1$ eigenfunctions of $W$. Equality in the eigenvalue comparison would make this combination an eigenfunction on $W$ by its Rayleigh quotient. It vanishes on the nonempty open interior of $H_i$ in $W$, impossible by connectedness. For convergence approximate the first $j$ eigenfunctions of $W$ in $H^1_0$ by smooth compactly supported functions. Their supports eventually lie in $W_i$, giving the upper bound by the minimum-maximum principle. Monotonicity gives the lower bound.

Only finitely many indices with $\lambda_j(W)\le k^2$ could realize $k^2$ on $W_i$. For each such index convergence excludes the case $\lambda_j(W)<k^2$ eventually and strictness excludes equality. This contradiction finishes the proof.

**Scope.** The first part excludes simple resonances even with material on both sides of the wall. The second part excludes all resonances for approach from inside to a connected filled region. These are restrictions on accumulation over varying mixtures. A single competitor matching the two separately prescribed waves would work at every mixture and need not give a sequence of different obstacles.

[Finite checks](check_simple_cavity.py) cover the projection off a single mode, the graph identity, the factorial bound in (3) and multiplicities on rectangles.
