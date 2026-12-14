# Shrinking disks at a singular point of a curved zero arc

In the [regular contact theorem](no-contact-along-a-regular-zero-arc.md) an approaching collection can reach only points where all the limiting gradients vanish. We now allow **any vanishing orders**. The collection can be any bounded number of disks shrinking to the same point. The disks need no relative size or separation estimates. We also permit arbitrarily many bodies if they satisfy the covering condition below.

The argument uses a single prescribed traveling plane wave. It therefore applies to either wave in a proposed two-wave match. It uses the fact that the limiting field has an incident plane wave at infinity. The two real components of an arbitrary local Helmholtz input need not have this property.

## 1. Statement

Fix $k>0$. Let $u$ be the total field for one plane wave $e^{ikd\cdot x}$ on a connected exterior in the plane. Let a real analytic regular curve $\Gamma$ of zeros of $u$ pass through a fluid point $p$. Here regularity means a nonzero tangent of the curve. Both components of the field can have zero gradient at $p$. Assume the arc is **not straight**. Translate $p$ to zero, absorbing the constant phase of the incident wave by the same scalar rotation on all fields.

In a fixed disk $B$ about zero with closure in that exterior, let the only material for a sequence of total fields $u_n$ be nonempty collections $C_n$ of separated sound-soft bodies with $C^2$ boundaries, shrinking to zero in the sense
$$
                 \sup_{\overline C_n}|x|\longrightarrow0 .
$$
The fields solve $(\Delta+k^2)u_n=0$ off the bodies and vanish on their boundaries. Assume the zero extensions converge to $u$ in $L^2(B)$. Suppose there are a fixed integer $L$, fixed $\gamma>0$ and radii $r_n\to0$ such that
$$
 \begin{aligned}
   & C_n\ \text{contains a disk of radius } r_n,\\
   & \overline C_n\ \text{can be covered by at most }L
          \text{ disks of radius } r_n^\gamma .
 \end{aligned}                                                     \tag{1}
$$
Enlarging the cover radii by a fixed factor makes no difference, by decreasing $\gamma$. In particular a bounded number of disks satisfies (1) by taking $r_n$ equal to the largest radius and allowing a factor two. A single covering disk suffices for a cluster whose inradius is bounded below by a fixed positive power of its diameter.

**Theorem.** There cannot be arcs of zeros of $u_n$ in the fluid approaching $\Gamma$ locally through the punctured neighborhood. More precisely, it is impossible that each point on a punctured subarc ending at zero is approached, along the sequence, by nonisolated fluid zeros of $u_n$.

This rules out the following way of making a counterexample. A smaller obstacle has additional components contracting to a point on a limiting second wall, the field converges locally as above, and matching larger obstacles have exposed walls tending to that curved arc. Indeed far-field equality forces the smaller field to vanish on the exposed walls, by exterior uniqueness. No lower bound on the distance of the extra bodies from those walls is used. The same conclusion applies if the material approaches the arc from inside. In particular, for a closed analytic simple zero wall the nonstraight condition holds at every point by analytic continuation.

One source of the field convergence is a fixed main obstacle, or one converging in $C^2$ charts away from $B$, with the added bodies shrinking to zero in $B$. In this case the capacity tends to zero by a logarithmic cutoff on an enclosing disk, and the small-source estimate [in Section 4 here](perturbations-on-a-growing-disk.md) and boundedness of the main exterior solve give convergence. In detail, the additional source has total variation at most a constant times the capacity times the local input norm, with $k$ normalized by dilation. Its return through the main scatterer is bounded by its total variation since there is fixed separation. Absorption and convergence of the main problem give a bounded local input and a source tending to zero. The logarithmic kernel is locally square integrable uniformly under the small translations. The source construction gives the zero extension in the bodies. This also treats finitely many separated shrinking clusters by including their other contributions in the smooth local input.

The proof has three steps. We show that any normalized change of the field from going around the cluster has a finite expansion in circular waves in the limit. We use the smaller of two changes to follow the zeros repeatedly. Finally we show two independent finite circular expansions cannot share the curved arc through their center.

## 2. The signals from the cluster

Use a smaller fixed disk $B$ whose first Dirichlet eigenvalue is larger than $k^2$. For each real unit vector $e=(e_1,e_2)$ let
$$
  f_n=e_1\Re u_n+e_2\Im u_n,\qquad
  \nu_n=(\Delta+k^2)f_n,\qquad
  M_n(x)=\langle\nu_n(y), J_0(k|x-y|)\rangle .                     \tag{2}
$$
We suppress the dependence on $e$, which can vary with $n$. The measure is the boundary derivative towards the fluid times arclength. It belongs to $H^{-1}(B)$ with uniform norm, by the energy estimate obtained using the test $\chi^2 f_n$ on a slightly larger disk. Its support tends to zero. For functions on that support the pairing uses a cutoff equal to one nearby. In particular $\nu_n\to0$ weakly on fixed smooth tests. This follows from the convergence of the fields and the homogeneous limiting equation, passing to a subsequence of $e$ if needed.

Let $v_n\in H^1_0(B)$ solve $(-\Delta-k^2)v_n=\nu_n$. Put $g_n=f_n+v_n$, a regular solution in $B$. Then
$$
       \langle\nu_n,g_n\rangle
          =\int_B (|\nabla v_n|^2-k^2 |v_n|^2)
                         \ge c\|v_n\|_{H^1(B)}^2 .                 \tag{3}
$$
Indeed $f_n$ has zero trace on the bodies and $v_n=g_n$ there. The functions $g_n$ are bounded with all derivatives on smaller disks and converge there, for convergent $e$, to the corresponding combination of $\Re u,\Im u$. To see this, $v_n$ is bounded in $H^1_0$ and every weak limit is zero by coercivity. Interior estimates apply to $g_n$.

The two limiting real fields are independent, by continuation to infinity and the nondecaying incident terms. Consequently there are an integer $m$ and $c>0$ such that at the center of the disk in (1) some derivative of $g_n$ of order at most $m$ has modulus at least $c$, uniformly for unit $e$. Otherwise compactness and analyticity give a nonzero combination with all derivatives zero. Taylor expansion on the inscribed disk gives
$$
                \langle\nu_n,g_n\rangle\ge c r_n^{2m+2}.          \tag{4}
$$
In fact after dilation the polynomial of degree $m$ has some coefficient of modulus at least $c' r_n^m$. Its $L^2$ norm on the unit disk has the same lower bound up to a constant by equivalence of norms. The remainder costs $O(r_n^{m+1})$ there, and scaling back contributes a further $r_n$ to the norm. Use $v_n=g_n$ inside the disk and (3).

For each integer $j$ define
$$
       \psi_j(y)=J_{|j|}(k|y|)e^{ij\arg y},\qquad
                        b_{n,j}=\langle\nu_n,\psi_j\rangle .
$$
They are regular at zero. We will prove that for some fixed $K$, the real linear map
$$
               e\longmapsto (b_{n,j})_{|j|\le K}                  \tag{5}
$$
has norm tending to zero and least singular value at least $c r_n^{2m+2}$. The target is given its ordinary Euclidean norm on the real subspace with $b_{n,-j}=\overline{b_{n,j}}$. If $\lambda_n$ is the norm of the image of a unit vector and its normalized image tends to $(b_j)$, we will also have
$$
               M_n/\lambda_n\longrightarrow
                            \sum_{|j|\le K} b_{-j}\psi_j            \tag{6}
$$
on all compact sets in the two complex coordinates $z=x_1+ix_2$, $w=x_1-ix_2$, with derivatives. For $M_n$ use the entire series in the squared distance. Formula (6) uses
$$
          J_0(k|x-y|)=\sum_{j\in\mathbb Z}\psi_j(x)\psi_{-j}(y),
$$
obtained by averaging $e^{ik\theta\cdot x}e^{-ik\theta\cdot y}$ over unit $\theta$ and expanding both exponentials in angular Fourier series. The series converge on compact complex products by the factorial denominators.

### Why finitely many angular coefficients suffice

This is where (1) enters. Put $s=r_n^\gamma$. Replace the action of $\nu_n$ on smooth functions by a functional $T_n$ consisting of derivatives through fixed order $N$ at the at most $L$ covering centers, discarding unused disks. The centers all tend to zero. To construct $T_n$, use cutoffs $\chi_i$ supported in the doubled disks, summing to one near the support, with gradient bounded by $C_L/s$. For example take cutoffs equal to one on slightly enlarged disks and multiply each by the product of one minus the preceding cutoffs. Pair $\nu_n$ with the sum of the $\chi_i$ times the Taylor polynomials at the respective centers. Then
$$
         |\langle\nu_n,f\rangle-T_n(f)|
                     \le C s^{N+1}\|f\|_{C^{N+1}}.                \tag{7}
$$
Indeed the remainders after cutoff have value $O(s^{N+1})$, gradient $O(s^N)$ and support of area $O(s^2)$, so apply the $H^{-1}$ bound. Choose $N$ so that $\gamma(N+1)>2m+2$. The constants in (7) are uniform for the functions $g_n$ on a smaller fixed disk, every fixed finite set of modes, and the kernels in (2) on each compact complex product.

Write $a_j=T_n(\psi_j)$ and let $\delta_n$ bound the distances of the centers from zero, with $\delta_n>0$ tending to zero. We claim that some $K,C$ depending only on $k,N,L$ give
$$
    |a_j|\le H(C\delta_n)^{|j|-K} K!/|j|!\quad (|j|>K),
                    \qquad H=\max_{|i|\le K}|a_i|.               \tag{8}
$$
The coefficients of $T_n$ itself need no bounds. In particular the covering centers can coalesce at unrelated rates.

Apply $T_n$ in the variable $y$ to the plane wave
$$
     \exp\left(\frac{ik}{2}
       \big((y_1+iy_2)\zeta+(y_1-iy_2)/\zeta\big)\right).
$$
The resulting function on the punctured complex plane has Laurent coefficients $c_j=i^{|j|}a_j$ by the exponential series. It is a sum of at most $L$ terms
$$
             P_i(\zeta)e^{A_i\zeta+B_i/\zeta},\qquad
        |A_i|+|B_i|\le C\delta_n ,
$$
with powers in $P_i$ between $-N$ and $N$. Write $D=\zeta\,d/d\zeta$. Eliminate one term of degree bound $q$ by applying the operator
$$
             \prod_{\ell=-q}^q (D-A_i\zeta+B_i/\zeta-\ell).
$$
Indeed conjugation by its exponential reduces the factors to $D-\ell$. The remaining polynomial degree bounds increase by at most $2q+1$. Starting with $q=N$ and repeating at most $L$ times gives a product of $J$ first-order factors annihilating the sum, with $J$ and all integer shifts $\ell$ bounded independently of $n$. One may pad the sum by zero terms to keep $J$ fixed.

At coefficient $j$, the unshifted term from choosing only $D-\ell$ has multiplier $\prod(j-\ell)$ of modulus at least $c|j|^J$ for large $|j|$. A term using $b\ge1$ multiplications by $\zeta$ or $\zeta^{-1}$ has multiplier bounded by $C\delta_n^b |j|^{J-b}$ and involves $c_{j+l}$ with $|l|\le b$. Absorb terms with $l=0$. Thus, enlarging $K$ beyond $2J$ and all needed thresholds,
$$
           |c_j|\le C_0\sum_{1\le |l|\le J}
                 (\delta_n/|j|)^{|l|}|c_{j+l}|\quad(|j|>K).
$$
For integers $q>K$ use $S_q=\sup_{|j|\ge q}|c_j|$. The supremum is finite since the function is holomorphic near the unit circle. Taking the supremum in the last display gives
$$
                   S_q\le 2C_0\sum_{b=1}^J
                                (\delta_n/q)^b S_{q-b}.
$$
For $q-b\le K$ first bound $S_{q-b}\le\max(H,S_{K+1})$. The inequality at $K+1$ implies $S_{K+1}\le H$ for large $n$. Now induction gives $S_q\le H(C\delta_n)^{q-K}K!/q!$ for $q>K$. In detail for $q-b\ge K$ the ratio contributed after substitution to the proposed right side is at most $2C_0 C^{-b}q!/((q-b)!\,q^b)\le 2C_0 C^{-b}$. If $q-b<K$, replace $b$ in this comparison by $q-K$ and retain the extra factor $(\delta_n/q)^{b-q+K}$. A sufficiently large $C$ handles the finite sum. This proves (8).

A regular Helmholtz solution uniformly bounded on a fixed small circle and its interior has coefficients in the $\psi_j$ basis bounded by $C_1 C_2^{|j|}|j|!$. Indeed divide the Fourier coefficients there by $J_{|j|}$ at the fixed small argument, using its alternating series. The expansion converges with derivatives on smaller disks. Apply this to $g_n$. By (8) the tail in $T_n(g_n)$ above $K$ costs $O(\delta_n H)$, by a geometric series, and the lower orders cost $O(H)$. Thus (4) and (7) give $H\ge c r_n^{2m+2}$. The finitely many coefficients in (5) differ from those for $T_n$ by $o(r_n^{2m+2})$, proving the asserted lower bound. Their upper bound tending to zero follows from weak convergence on fixed smooth tests. Finally the same tail argument for $T_n$ applied to the kernel, followed by (7), gives (6). Derivative convergence follows either by the same estimates or Cauchy's formula. This proves the claims about the two signals.

## 3. Going around the cluster using the smaller signal

Choose real orthonormal directions $e_{1,n},e_{2,n}$ of the map (5) so the images are orthogonal with lengths $0<\lambda_{1,n}\le\lambda_{2,n}$. Pass to a subsequence on which the directions and normalized images converge and the ratio $\lambda_{1,n}/\lambda_{2,n}$ has limit $\beta\in[0,1]$. Write $f_{j,n}$ for the corresponding real fields, $F_j$ for the two limiting real fields, and $M_{j,n}$ for (2). By (6),
$$
                       M_{j,n}/\lambda_{j,n}\to M_j .
$$
Here $M_1,M_2$ are real independent finite circular expansions centered at zero, by orthogonality of the limiting coefficient vectors. We use the same letters for complex continuations.

Near zero write the complexified limiting arc as $w=S(z)$ with $S(0)=0$ and $S'(0)\ne0$. This follows by analytically parametrizing the arc with nonzero velocity. Then $F_j(z,S(z))=0$. The function $(F_1)_w(z,S(z))$ is not identically zero. Otherwise the two first derivatives vanish there by differentiation, and Cauchy uniqueness on a real subarc gives $F_1\equiv0$. So we can choose a small positively oriented circle $|z|=a$ based at a physical point $z_0$ on the specified punctured arc, with both $S(z)$ and $(F_1)_w(z,S(z))$ nonzero along the circle. The graph stays inside a fixed small product of coordinate disks. The $w$ path winds **positively once** about zero, since $S$ is holomorphic with a simple zero. Both paths therefore wind positively once about the respective projections of every source in $C_n$ for all large $n$.

We detail the continuation and its size. The kernel $\tfrac14 Y_0(k|x-y|)$ is a real fundamental solution for $\Delta+k^2$, with singular part $(2\pi)^{-1}\log|x-y|$. Its complex expression has logarithmic part
$$
 \frac{1}{4\pi}J_0\left(k\sqrt{(z-y)(w-\bar y)}\right)
                          \big(\log(z-y)+\log(w-\bar y)\big),      \tag{9}
$$
identifying a source point with its complex coordinate. The remainder is entire in the squared distance, by the [order-zero series](https://dlmf.nist.gov/10.8#E2). Subtracting this real kernel applied to $\nu_n$ leaves a regular solution on $B$. The source term tends to zero with derivatives on fixed compact chains about the loop and the starting point, with logarithms continued from their physical sum. Indeed the kernels on the support, cut off near zero, vary in a compact set of smooth tests on each such chain. Use the weak convergence and uniform $H^{-1}$ bound. The regular remainder converges on a small physical circle by interior convergence off zero, and hence on a smaller product by the regular Fourier series. Thus on the first traversal the chosen determinations of $f_{j,n}$ converge with derivatives to $F_j$. By (9) the exact change on return is
$$
                              i M_{j,n},                          \tag{10}
$$
since the two logarithms contribute $4\pi i$ in total. No wall continuation at the point zero has been assumed for $u_n$.

The simple zero of $F_1$ along the loop gives a nearby simple root for $f_{1,n}$ in the $w$ coordinate. At the start this is a common root for $f_{1,n},f_{2,n}$. In fact the assumed nonisolated physical zeros near $z_0$ lie on this unique graph and the identity theorem applies. After $s$ complete traversals the first row has changed by $is M_{1,n}$ on the starting chart. For any sufficiently small fixed $t_0>0$, the first row stays uniformly close enough to follow this root all the way for
$$
                             0\le s\le t_0/\lambda_{1,n}.
$$
To see this cover the loop by finitely many sufficiently small overlapping product charts. Use simple-root contours in $w$ around the reference graph with a uniform positive lower bound of $|F_1|$ on the contours, and shrink base disks for compatibility on overlaps. The first-traversal convergence and the bound $s\lambda_{1,n}\le t_0$ preserve the contours and give unique nearby roots. Each new traversal adds (10) to the determinations on the whole chain. The second field remains zero on the followed graphs by the identity theorem on each overlap. **No size bound on the second field is needed to follow the first root.**

For fixed $0<t<t_0$ take $s=\lfloor t/\lambda_{1,n}\rfloor$. On the starting disk the selected root tends to the graph $w=S_t(z)$ satisfying
$$
                    (F_1+itM_1)(z,S_t(z))=0,\qquad S_0=S .       \tag{11}
$$
This root depends holomorphically on small complex $t$. The second zero identity, multiplied by $\lambda_{1,n}/\lambda_{2,n}$ before passing to the limit, gives
$$
                         (\beta F_2+it M_2)(z,S_t(z))=0 .         \tag{12}
$$
Both identities extend to small complex $t$ by holomorphy.

If the graph moves with $t$, then $(z,t)\mapsto(z,S_t(z))$ has open image near a point with nonzero $t$ derivative. Eliminating $t$ gives
$$
                           F_1 M_2-\beta F_2 M_1=0                \tag{13}
$$
on an open product patch, hence locally on the physical slice and throughout the connected physical exterior by continuation. This is impossible for $\beta=0$ because $F_1,M_2$ are nonzero. For $\beta>0$ the two fields $F_1,\beta F_2$ are invertible real combinations of $\Re u,\Im u$. Apply the inverse matrix also to $M_1,M_2$, obtaining two real finite circular expansions $N_1,N_2$. Equation (13) becomes $(\Re u)N_2-(\Im u)N_1=0$.

For completeness take $x=R e$ with $e$ a unit vector and $0<|d\cdot e|<1$. Each $N_j(Re)$ has leading term
$$
         R^{-1/2}\big(A_j(e)e^{ikR}+\overline{A_j(e)}e^{-ikR}\big)
$$
with error $O(R^{-3/2})$ by the [fixed-order expansions](https://dlmf.nist.gov/10.17). The coefficients $A_j$ are trigonometric polynomials with a nonzero constant multiplier on each corresponding circular coefficient. Multiply the identity by $\sqrt R$ and use $u(Re)=e^{ik R d\cdot e}+O(R^{-1/2})$. The resulting four real frequencies $\pm k(1+d\cdot e),\pm k(1-d\cdot e)$ are distinct. Averaging against the respective exponentials gives both $A_2+iA_1=0$ and $A_2-iA_1=0$. Thus both polynomials vanish for all such directions and hence identically, impossible.

Consequently $S_t=S$. Equations (11) and (12) force both $M_1,M_2$ to vanish on the starting arc, hence along $\Gamma$ through zero.

## 4. Two finite circular expansions cannot have this arc

We prove a separate fact. If two independent real finite sums of the $\psi_j$ vanish on the same analytic arc, then locally the arc lies on a line through the expansion center or a circle about that center. In particular this is impossible for the nonstraight arc through zero in Section 1.

On an arc away from zero write $\rho=k|x|$, $\eta=e^{i\arg x}$, $t=1/\rho$. Suppose both $\rho$ and $\eta$ vary. Work on a smaller arc with $\rho$ a local parameter. The Bessel recurrence gives polynomial vectors $R_l=(A_l,B_l)$ for $l\ge0$,
$$
       R_0=(1,0),\quad R_1=(0,1),\quad
       R_{l+1}=2lt R_l-R_{l-1},\qquad
       J_l(\rho)=A_l(t)J_0(\rho)+B_l(t)J_1(\rho).
$$
Consecutive vectors have determinant 1. For $l\ge1$ the degree of $B_l$ is $l-1$ with nonzero leading coefficient. For $j>l$ the determinant of $R_l,R_j$ is not the zero polynomial. In fact start at $j=l,l+1$ with values $0,1$ and apply the same recurrence to see degree $j-l-1$ for $j>l$.

Each finite sum with coefficients $c_i$ has coefficient vector
$$
                       Q(t,\eta)=\sum_i c_i\eta^i R_{|i|}(t)
$$
against $(J_0,J_1)$. The determinant of the two such vectors is a nonzero Laurent polynomial. To check this, choose the first of the two real sums with largest absolute index $m$ among the two. By reality its highest signed index is $m$. If the second has the same highest signed index, subtract a complex multiple of the first to cancel it. The resulting second sum is nonzero by independence. Its highest signed index $l$ satisfies $-m\le l<m$. If $l=-m$ it is a pure mode and cannot vanish on an arc of varying radius. Otherwise the highest power of $\eta$ in the determinant has coefficient a nonzero multiple of $\det(R_m,R_{|l|})$. This proves the claim in the case under consideration.

The determinant must vanish along the arc since $J_0,J_1$ have no common positive zero by $J_0'=-J_1$ and uniqueness. Thus $\eta$ is algebraic over the rational functions of $t$. If either coefficient vector is nonzero on a subarc, the ratio $J_1(\rho)/J_0(\rho)$ is then algebraic there. Indeed away from zeros of $J_0$ one may divide by the second entry of that vector, which cannot vanish there when the vector is nonzero. This is impossible. A polynomial identity for this meromorphic ratio extends by analytic continuation, and each finite pole must be a zero of its leading polynomial coefficient after clearing denominators. Yet $J_0$ has infinitely many positive zeros by the large-argument expansion, and they are simple.

It remains to exclude simultaneous vanishing of the two entries of the first $Q$ along the arc. That sum is real with highest signed index $m\ge1$, since order zero alone cannot vanish on an arc of varying radius. The entries are polynomials in $t$ over the field of rational functions of $\eta$. If coprime, a polynomial Bézout identity after clearing denominators precludes common zeros except at finitely many $\eta$. Otherwise a common divisor of positive degree in $t$ gives simultaneous zeros with $|\eta|$ arbitrarily large. Indeed specialize its monic form and the two factorizations away from the finitely many poles of their coefficients, and take any complex root of the divisor in $t$.

Along such a sequence, if $t$ stays bounded on a subsequence, pass to a limit after dividing $Q$ by $\eta^m$. This forces $R_m$ to vanish there, impossible by the consecutive determinant. If $|t|\to\infty$, divide the second entry by $\eta^m t^{m-1}$. Only the nonzero leading coefficient of $c_m B_m$ survives, again impossible. This proves the separate fact and the theorem.

**A path version.** The proof also works for a center off the arc if the limiting simple zero graph can be followed around a fixed loop on which the sum of the two winding numbers about the projected center is nonzero. More precisely assume the loop and its graph are in the product disk of regular continuation of the source-free remainders in Section 3, avoid the center in both coordinates, return to the original germ, and have simple $w$ roots for the limiting first row used there. Use the same hypothesis of accumulating physical zeros near the start. The change in (10) is multiplied by half that integer sum, which only rescales $t$. Section 4 then requires constant radius or constant angle on the arc. For a center on the curved arc no extra loop hypothesis is needed.

**What worked.** The positive energy of the correction bounds its action on the local regular field from below. The Laurent recurrence converts this into a bound on a fixed number of angular coefficients even for disks at unrelated scales. Following the smaller change around the loop gives two independent limiting circular expansions. The [checks](check_singular_cluster.py) test the annihilating operators and the determinants in Section 4.

**Limit.** The proof uses (1), an isolated shrinking region, a limiting plane wave with outgoing correction, and a curved limiting zero arc. It does not handle arbitrary collections becoming thin faster than the covering condition permits at a singular point, or exclude a fixed pair of separated obstacles with matching data.
