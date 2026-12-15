# Opposite waves force two decaying inputs with independent radiation

Fix two distinct sound-soft obstacles $D_1,D_2$ with bounded $C^2$ walls and connected exteriors in $\mathbb R^n$, $n\ge2$, at $k>0$. For an entire Helmholtz input $p$, write $U_j(p)=p+w_j(p)$ for the total field and $F_j(p)$ for the far field of the outgoing correction. Say $p$ matches if $F_1(p)=F_2(p)$ in all observation directions. Put $e_d(x)=\exp(ikd\cdot x)$.

Let $G$ be the unbounded common exterior. Use the real Dirichlet multiplicity $h$ of $k^2$ on **any one** nonempty connected component of $E_i\setminus\overline G$, where $E_i$ is either individual exterior. One can take the smallest such multiplicity. For example take the gap between strictly nested walls. We count the complex dimensions
$$
 \begin{aligned}
   \mathcal Z &=\{p:\ p\text{ is entire Helmholtz},\
               p(x)\to0\text{ as }|x|\to\infty,\ F_1(p)=F_2(p)\},\\
   s&=\dim\mathcal Z,\qquad t=\dim F_1(\mathcal Z).
 \end{aligned}                                                       \tag{1}
$$
Thus $s-t$ counts decaying inputs which produce zero scattering at both obstacles. No decay is required of a matched plane wave.

**Theorem 1.** Suppose $a,b$ are two distinct matching plane-wave directions.

* If $b\ne-a$, then $s+4\le h$.
* If $b=-a$, then $2\le t\le s\le h-2$. In particular there must be two decaying inputs that match and whose common scattered far fields are linearly independent.
* Even a single matching direction requires $s\le h-2$.

More generally the number of distinct unoriented lines through matching plane-wave directions is at most $\lfloor(h-s)/2\rfloor$. At $h\le5$ the two possibilities are disjoint.

| Multiplicity | Two nonopposite matches require | Two opposite matches require |
|---|---|---|
| $4$ | $s=t=0$ | $s=t=2$ |
| $5$ | $s\le1$ | $2\le t\le s\le3$ |

For example, $h=4$ and exactly **one** independent decaying input rule out every pair of distinct prescribed directions. So do $h=5$, $s\ge2$ and $t\le1$. In Section 3 a finite interior calculation gives the same exclusions without computing the space of all decaying inputs, provided there is no shared exposed component.

## 1. Reversing the measured wave

Here is the construction with the sign of the layer specified. For one obstacle $D$, extend the total by zero through the material. With $\nu$ pointing out of $D$ let $\rho=-\partial_\nu U(p)$ on its boundary. If $S\rho$ denotes the single layer for the outgoing fundamental solution of $-(\Delta+k^2)$, then
$$
              U(p)=p+S\rho
$$
in the exterior, and the right side is zero in the material. This follows by applying $\Delta+k^2$ to the zero extension and using outgoing uniqueness. Let $\bar S$ denote the incoming layer with conjugated kernel. Define
$$
             q(p)=(\bar S-S)\bar\rho .                               \tag{2}
$$
The two layers in (2) have the same source. Their difference is an entire Helmholtz solution decaying at infinity. Complex conjugation gives
$$
            \overline{U(p)}=\bar p+q(p)+S\bar\rho .                   \tag{3}
$$
Thus the conjugated total field has the new incident term $\bar p+q(p)$ and an outgoing remainder.

If $p$ matches, the two functions $q(p)$ from the two obstacles agree everywhere. Indeed outside a large ball their difference is the difference of the conjugated scattered waves, which is zero by Rellich, minus an outgoing field. An entire outgoing solution is zero. In (3) the conjugated totals agree in $G$ and the incident terms now agree as well. Hence $\bar p+q(p)$ matches. It follows, for a matched $p$, that
$$
         \bar p\text{ matches}\quad\Longleftrightarrow\quad
                                      q(p)\text{ matches}.           \tag{4}
$$
This uses the same reversal as in the [earlier single-column argument](../scratchpad/reversed-column.md), written directly in physical space. The extra term is computable from the original pattern. In (2) the incoming radiation is the conjugate of the measured outgoing radiation, while the second layer is outgoing. These data determine an entire solution uniquely.

If $e_d$ matches, the two matching inputs $e_d$ and $e_{-d}+q(e_d)$ are independent modulo decaying inputs. Doing this for one direction per distinct line produces two independent classes per line. A finite plane-wave sum tending to zero must vanish by averaging its squared modulus over expanding balls. The space of **all** matching entire inputs injects into the complexified eigenspace on the chosen component, by the [restriction and zero trace argument](how-fast-two-matching-directions-separate.md). Indeed vanishing of the total on an open set would force the incident field to be outgoing, hence zero. This proves the dimension bounds from above.

## 2. Why the two new scattered fields are independent

For one obstacle and a layer density $\sigma$, write $w=S\sigma$ and normalize its far field by
$$
              w(r\theta)=r^{-(n-1)/2}e^{ikr}(A(\theta)+O(r^{-1})).
$$
The flux identity gives
$$
       \Im\int_{\partial D}\bar\sigma\,S\sigma\,dS
                    =k\int_{S^{n-1}}|A(\theta)|^2\,dS(\theta).       \tag{5}
$$
In fact integrate $\bar w(\Delta+k^2)w$ over a large ball using the distributional source $-\sigma\,dS$. The volume terms are real and the boundary term tends in imaginary part to the right side. On conjugating the source pairing the sign is as displayed. Since the kernel of $S$ is symmetric, the incoming layer is its adjoint in this boundary pairing.

Suppose $q(p)$ from (2) gives zero scattering at $D$. Its trace on $\partial D$ is then zero. Conjugating (2) yields $(S-\bar S)\rho=0$ on the boundary. Pair with $\rho$ and use (5) to get $F_D(p)=0$. Conversely if $F_D(p)=0$, (2) is an entire outgoing solution outside a large ball and hence zero. We have shown
$$
                       F_D(q(p))=0\quad\Longleftrightarrow\quad
                       F_D(p)=0 .                                  \tag{6}
$$

At two opposite matches, (4) puts both $q(e_a)$ and $q(e_{-a})$ in $\mathcal Z$. The operation $p\mapsto q(p)$ is conjugate linear. A dependence of their scattered fields would, by (6), give zero scattering for a nonzero combination of $e_a,e_{-a}$. Such a combination cannot vanish on all of $\partial D$. It is constant along lines perpendicular to $a$, so it would vanish throughout the bounded material. This proves $t\ge2$ and completes Theorem 1.

More generally for any complex subspace of matching inputs whose conjugates also match, (2) produces decaying matches with the **same scattered rank** as that subspace by (6). This distinguishes the count of independent incident terms from the count of independent radiated patterns.

## 3. A finite calculation without testing directions

Suppose there is no shared exposed material component. Use the bounded open set $B=\mathbb R^n\setminus\overline G$, the direct sum $X$ of the two complex Dirichlet spaces on $B\cap E_i$, and the linear map $f\mapsto L_f$ in [the exact interior test, equations (4)–(6)](exact-interior-test-for-any-two-obstacles.md). In particular $\mathcal H=\{L_f|_B:f\in X\}$, and this parametrization is injective. The dimension of $X$ may be larger than $h$, which refers to just one connected component. For $K\Subset W$ with connected gap, $B=W$ and
$$
        L_f(x)=\int_{\partial W}\Phi_k(x,y)\partial_{\nu_W} f(y)\,dS_y.
$$

Define the complex linear map
$$
       J f=\frac{L_f-\overline{L_{\bar f}}}{2i},\qquad
       \mathcal Z_*=\mathcal H\cap\{Jf|_B:f\in X\}.                  \tag{7}
$$
For a real basis of eigenfunctions the columns of $J$ are just the imaginary parts of the computed layers. Each $Jf$ is entire and decays, by cancellation of the identical sources. The restriction to $B$ identifies it uniquely. Let
$$
   s_*=\dim\mathcal Z_*,\qquad
   t_*=\dim\{Jg|_B:g\in X,\ L_g|_B\in\mathcal Z_*\}.                  \tag{8}
$$

**Theorem 2.** The upper and lower bounds of Theorem 1 all hold with $s_*,t_*$ in place of $s,t$. These two integers require only finite ranks of interior functions. In particular the table also holds with these substitutions.

**Proof.** Every member of $\mathcal Z_*$ comes from a unique decaying entire input, which matches by the interior test. This gives $s_*\le s$. For a matched input $p$ lifted to $g$ by $p|_B=L_g|_B$, the common scattered field in $G$ is $-L_g$. This is the reconstruction in the interior test. The latter is zero in $G$ if and only if $Jg=0$. Indeed if the difference in (7) is zero, the outgoing field is also incoming. Conversely if $L_g$ is zero in $G$, the entire solution $Jg$ is incoming outside a large ball and hence zero. It follows that $t_*$ measures exactly the scattered rank on $\mathcal Z_*$.

With the same lift $g$ we have
$$
                         q(p)=2i J\bar g .                           \tag{9}
$$
Both sides are entire. In $G$ their incoming parts agree since the scattered field is $-L_g$, so their difference is outgoing and must vanish. Consequently for opposite matches the two extra inputs of Section 2 lie in $\mathcal Z_*$, and $t_*\ge2$ by (6). This proves the theorem.

Here are concrete rank instructions. Let $P$ and $Q$ have columns $L_f|_B$ and $Jf|_B$ for a real basis of $X$. The matrix $P$ has independent columns. Then
$$
 \begin{aligned}
   s_* &= \operatorname{rank} P+\operatorname{rank} Q
                                       -\operatorname{rank}[P\ Q],\\
   T &=\{v:Pv\in\operatorname{range}Q\},\qquad
   t_* = \operatorname{rank}(Q|_T).
 \end{aligned}                                                       \tag{10}
$$
One may use the $L^2(B)$ Gram matrix of $[P\ Q]$ for all these operations, since its kernel is the kernel of the joint column map. The ranks are exact conditions. Small singular values in numerical quadrature are not certificates of zero.

In particular, whenever $Q$ is injective, $t_*=s_*$. For a nested comparison $K\Subset W$ this injectivity holds whenever $k^2$ is not a Dirichlet eigenvalue on $W$. If $Jg=0$ then $L_g$ is zero outside $W$ and has zero trace there. Its restriction to $W$ is a Dirichlet eigenfunction or zero, so $L_g=0$ inside as well. Injectivity of the lift gives $g=0$.

**What worked.** The incoming part of a reversed scattered wave determines a decaying entire field. Opposite measurements let us isolate it, and the flux identity prevents its scattered signal from disappearing. Taking the imaginary parts of the interior layers gives a finite test for those particular signals.

**Where this stops.** The dimension alternatives are necessary. Even the allowed case $s_*=t_*=2$ at $h=4$ does not produce two opposite matches. With shared exposed components, the incoming and outgoing layers in the interior test have the background obstacle in their equations. The free-space formula (9) was used only in its absence. Theorem 1 itself allows arbitrary shared components.

[Checks](check_reversed_inputs.py) verify the reversal identities, the two different rank counts and the layer sign for a radial solution.
