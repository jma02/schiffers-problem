# Two prescribed waves and thin regions with many components in each section

Let $D_1,D_2$ be distinct bounded sound-soft obstacles in $\mathbb R^n$, $n\ge2$, with $C^2$ boundaries and connected exteriors $E_i$. They may have disconnected material. Suppose their full complex far fields agree at $k>0$ for two distinct incident directions chosen in advance, possibly opposite. Let $G$ be the unbounded common exterior. Take **any** nonempty connected component $C$ of $E_i\setminus\overline G$.

Choose orthogonal coordinates $(x,y)\in\mathbb R\times\mathbb R^p$, $p=n-1$, and write $C_x=\{y:(x,y)\in C\}$. Suppose for almost every $x$ **each connected component** of $C_x$ has $p$-dimensional volume at most $A$. There is no restriction on how many such components occur, where they lie, or how their positions vary. Let $\mu$ be the first Dirichlet eigenvalue of a $p$-ball of volume $A$ and set
$$
  m=\begin{cases}7&n=2,\\5&n\ge3,\end{cases}
  \qquad \delta=k^2-\mu,\qquad
  a=\mu\min\{2/p,\ 2^{2/p}-1\}.
$$

**Theorem 1.** Necessarily $\delta>0$. If $\delta<a$, then
$$
 |C|\ \ge\ \frac{m\pi A}{\sqrt\delta}\,
       \Psi\left(\frac\delta a\right),\qquad
 \Psi(r)=\frac{2}{\pi}\left(\arccos\sqrt r-\sqrt{r(1-r)}\right).
                                                                      \tag{1}
$$
Thus the required volume diverges as the component bound decreases to the cross section having first eigenvalue $k^2$. The leading factor $m\pi$ is sharp for the underlying eigenvalue estimate $\lambda_m(C)\le k^2$. We do not claim sharpness for scattering.

* In the plane $A=w$ is an upper bound on lengths of straight intervals in one direction, $\mu=\pi^2/w^2$ and $a=2\mu$. In particular a region with no interval longer than $\pi/k$ in that direction is impossible. At $w=1.1\pi/k$ the required area is more than $5.9$ times the area of a disk with first eigenvalue $k^2$. The earlier [nodal area bound](four-nodal-domains.md) gives a factor just over four without a width restriction.
* In three dimensions $\mu=\pi j_{0,1}^2/A$ and $a=\mu$. For example, at $A=\pi(1.1j_{0,1}/k)^2$ the volume must exceed $2.7$ times the volume of a ball of radius $\pi/k$. Without a section hypothesis the [volume bound](five-eigenvalues-and-the-three-dimensional-volume.md) gives a factor of $2.24$.

The bound holds with any bounded open enclosure of $C$ in place of $C$ throughout, even if disconnected. In particular a fixed obstacle satisfying the small-volume exclusion with the section bound cannot have a strictly smaller nested competitor. Indeed in that case take the larger solid as enclosure. For arbitrary nonnested comparisons one must include any fluid cut off from the unbounded exterior when choosing the enclosure.

## 1. An estimate by sections

Here is a general eigenvalue inequality. Let $\Omega$ be bounded open and let $m$ be any positive integer with $\lambda_m(\Omega)\le k^2$, for Dirichlet eigenvalues counted with multiplicities. Suppose that the first eigenvalue of almost every nonempty $\Omega_x$ is at least $\mu>0$. On the empty section use zero for spectral sums. Then $\delta=k^2-\mu>0$ and for every $a>\delta$
$$
   \int_{\mathbb R}\sum_j
        \left(1-\frac{\lambda_j(\Omega_x)-\mu}{a}\right)_+\,dx
       \ \ge\ \frac{m\pi}{\sqrt\delta}\Psi(\delta/a).                 \tag{2}
$$
No regularity of $\Omega$ or its sections is assumed. The integrals are measurable. For example $\{x:\lambda_j(\Omega_x)<b\}$ is open, by using a finite-dimensional space of compactly supported smooth test functions whose supports stay in the nearby sections. Such tests suffice by approximation.

Choose an $m$-dimensional real space $S$ with every Rayleigh quotient at most $k^2$, and extend its members by zero. Use the Hilbert space $H=L^2(\mathbb R^p)$ for the functions $u(x)=u(x,\cdot)$. Each $u$ is continuous in $x$ with values in $H$, by the one-dimensional Sobolev theorem. For almost every $x$ its slice belongs to $H^1_0(\Omega_x)$ by approximation from $C^\infty_c(\Omega)$ and passage to a subsequence converging in $H^1$ on almost every slice. Use one common full-measure set for a basis. On $S$ define the nonnegative forms
$$
    Q_x[u]=\int_{\Omega_x} (|\nabla_y u|^2-\mu|u|^2)\,dy,
                       \qquad Q=\int Q_x\,dx .
$$
For every $u\in S$,
$$
           \int_{\mathbb R}\big(\|u'(x)\|_H^2-\delta\|u(x)\|_H^2\big)\,dx
                                                       \le -Q[u].    \tag{3}
$$
A nonzero compactly supported function cannot have zero derivative in $x$, so $\delta>0$.

Fix $0<L<\pi/\sqrt\delta$ and let $x_i=b+iL$, $i\in\mathbb Z$, with $0\le b<L$. On any interval of length $L$, among paths with endpoint values $v,w\in H$ the integral on the left of (3) is minimized by the solution of $u''+\delta u=0$ with these endpoints. Subtract this path, integrate the cross term by parts and apply the Dirichlet interval inequality to the remainder. With $s=\sqrt\delta L$, the minimum equals
$$
     \frac{\sqrt\delta}{\sin s}
      \big[\cos s(\|v\|^2+\|w\|^2)-2\langle v,w\rangle\big]
      \ \ge\ -\sqrt\delta\tan(s/2)(\|v\|^2+\|w\|^2).
$$
Thus, writing $G_b[u]=\sum_i\|u(x_i)\|^2$,
$$
                     0\le Q\le c G_b,\qquad
                      c=2\sqrt\delta\tan(s/2).                      \tag{4}
$$
The form $G_b$ is positive definite. Zero samples would give $\int\|u'\|^2\ge(\pi/L)^2\int\|u\|^2$, contradicting (3) for nonzero $u$.

Represent the forms by matrices in an $L^2$-orthonormal basis of $S$. Put $Q_b^{\rm sum}=\sum_i Q_{x_i}$, defined for almost all $b$. Only finitely many terms are nonzero. Take a $G_b$-orthonormal basis of $S$. Its vectors of sampled values are orthonormal in the direct sum of the section $L^2$ spaces. Expanding in the Dirichlet eigenfunctions on the sections and using Bessel's inequality gives
$$
       m-\frac1a\operatorname{tr}(G_b^{-1}Q_b^{\rm sum})
           \le\sum_{i,j}
            \left(1-\frac{\lambda_j(\Omega_{x_i})-\mu}{a}\right)_+ . \tag{5}
$$
Indeed each spectral weight on the left multiplies the squared norm of the projection of that section eigenfunction onto the sampled space. Discard negative weights and bound each remaining squared norm by one.

The dependence of the orthonormalization on $b$ matters here. We claim
$$
              \int_0^L\operatorname{tr}(G_b^{-1}Q_b^{\rm sum})\,db
                                                          \le cm .   \tag{6}
$$
In fact $\int_0^L Q_b^{\rm sum}\,db=Q$. For almost every $b$ the positive semidefinite matrix $Q_b^{\rm sum}$ kills the kernel of $Q$, by testing on a basis of that kernel. Let $Q^\dagger$ be the inverse on its range, extended by zero on its kernel. For $v$ in the range of $Q$,
$$
   v^T G_b^{-1}v=\sup_z (2v^T z-z^TG_b z)
         \le\sup_z(2v^T z-z^TQz/c)=c\,v^TQ^\dagger v
$$
by (4). Apply this to the columns of the positive square root of $Q_b^{\rm sum}$ and integrate. This gives (6), with $\operatorname{rank}Q$ in place of $m$ on the right.

Integrating (5) over $b$ now gives the lower bound $m(L-c/a)$ on the left of (2). Maximizing in $L$ gives
$$
                    L=\frac2{\sqrt\delta}\arccos\sqrt{\delta/a}.
$$
This proves (2). The averaging is an integral identity for every region.

## 2. Turning the section estimate into a volume bound

For the component hypothesis of Theorem 1, consider a single connected component of a section, of $p$-volume $v\le A$. By Faber–Krahn its first eigenvalue is at least $\mu(A/v)^{2/p}$. Its second eigenvalue is at least $\mu(2A/v)^{2/p}$ by applying the same inequality to the positive and negative parts of a second eigenfunction. This argument uses the simplicity of the ground state on a connected open set. The sign parts have the given Rayleigh quotient by testing the equation and lie in the Dirichlet spaces of their sign sets by truncation and approximation, as in [the directional energy estimate](fourier-volume-bound-for-two-waves.md).

With the prescribed $a$, only the first eigenvalue contributes to (2) on that component. Its contribution is at most
$$
                 \left(1-\frac{\mu}{a}
                         \left[(v/A)^{-2/p}-1\right]\right)_+
                 \le v/A ,
$$
by the tangent inequality at one and $a\le 2\mu/p$. The Dirichlet form on an open set splits over its connected components by compactly supported approximation. Summing and integrating bounds the left of (2) by $|\Omega|/A$. Thus (1) follows for any $\Omega$ with $\lambda_m(\Omega)\le k^2$.

For the scattering application, on each $C$ the four real and imaginary fields are independent Dirichlet eigenfunctions at $k^2$, by the [restriction and independence argument](five-eigenvalues-and-the-three-dimensional-volume.md). This gives $m=5$ as the ground state is simple. In the plane the [four nodal domains theorem](four-nodal-domains.md) supplies a real combination with at least four nodal domains. At least three eigenvalues lie strictly below $k^2$. Otherwise use the restrictions of that combination to three nodal domains, extended by zero. Each has Rayleigh quotient $k^2$, as does every nonzero vector of their span. A nonzero vector in the span orthogonal to all lower eigenfunctions must be a $k^2$ eigenfunction. It vanishes on a fourth nodal domain, contradicting continuation. This gives $m=7$ in the plane. The enclosure assertion follows by Dirichlet domain monotonicity.

To see sharpness of the leading constant in the spectral inequality, take a product of the $p$-ball with an interval of length $m\pi/\sqrt\delta$. Separation of variables with the transverse ground state supplies $m$ eigenvalues at most $\mu+\delta=k^2$. The volume equals the right side of (1) with $\Psi$ replaced by one. As $\delta/\mu\downarrow0$, $\Psi(\delta/a)\to1$.

**What worked.** The grid estimate (4) gives control of the vertical excess energy by the sampled norm for every offset. Integrating (5) without compensating for the change of basis would not give (6). The matrix inequality compensates for this change even when some fields are exact transverse ground states.

**Limit.** Wide components can violate the hypothesis on $A$. For such regions (2) still gives information if a lower bound on section eigenvalues is available. Neither the product examples nor the one-dimensional sampling argument construct equal scattering data. The [checks](check_thin_sections.py) cover the two numerical examples, the scalar extremum and the singular matrix case in (6).
