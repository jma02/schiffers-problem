# Counting buried obstacles from angular functions of one boundary measurement

Fix one traveling plane wave at $k>0$ and its complete complex far field. Let $Q$ be a bounded smooth connected test domain with connected exterior and let $k^2$ lie outside its Dirichlet spectrum. Write $N_Q$ for its number of Dirichlet eigenvalues strictly below $k^2$. Consider a finite family of matching admissible sound-soft obstacles compactly contained in $Q$. Let $a,p$ be the common complex total field and its outward normal derivative on $\partial Q$, continued from the measured exterior. These data also specify a test for whether such a family can exist. For example, with a connected verified outer obstacle $W$, a continuation onto the connected exterior of a smaller guard agrees there with every putative match inside that guard by unique continuation. A collar germ reached along an unverified branch does not suffice.

## A third directional test from the same two real phases

On the circle choose the three real analytic profiles
$$
      f_1(t)=\cos t,\qquad f_2(t)=\sin t,\qquad
      f_3(t)=1+\sqrt{2/3}\cos(2t).
$$
For each pair let $b_{ij}$ be any periodic primitive of $f_i'f_j'-f_if_j$. Such a primitive exists. For a first harmonic the integral vanishes by integration by parts, and $\int(f_3'^2-f_3^2)=0$ by the stated normalization. On $\partial Q$ put $t=\arg a$ and $l_i=|a|f_i(t)$, assigning arbitrary angle at zeros. Let $\Lambda_Q$ be the empty interior Dirichlet-to-Neumann map for $\Delta+k^2$. Compute the real symmetric matrix
$$
 M_{ij}=\int_{\partial Q}
 [f_i(t)f_j(t)\Re(\bar a p)+b_{ij}(t)\Im(\bar a p)]\,dS
       -\langle l_i,\Lambda_Q l_j\rangle .                         \tag{1}
$$
Any compatible nonempty family has $\int_{\partial Q}\Im(\bar a p)=0$, making all primitive constants immaterial. If the total flux fails this test, the proposed guard contains no candidate.

**Theorem.** If $L\ge1$ physical candidates are compactly contained in $Q$ and have the given exterior germ, and $L_c$ of them are connected, then
$$
 3\lceil\log_2 L\rceil+n_{\le0}(M)\le N_Q,\qquad
 3(L_c-1)+n_{\le0}(M)\le N_Q\quad (L_c\ge1).                    \tag{2}
$$
The whole nullspace counts in $n_{\le0}$. In particular $n_{\le0}(M)>N_Q$ rules out even one candidate inside this surface. A ball enclosing the common hidden region gives a test of the full list. A guard inside $W$ bounds only matches contained in that guard unless all proper fillings have been localized there. [Tree witness](../finite-list/finite_list.tex#L467) · [Confinement of the charged chambers](../finite-list/finite_list.tex#L2757)

To prove (2), let $R$ be the filled join of the candidates, a variational match compactly contained in $Q$. Use its native complex total $U$, extended by zero on $R$. Set $\rho=|U|$, $J=\Im(\bar U\nabla U)$ and $\theta=\arg U$ on the nonzero fluid. The functions $v_i=\rho f_i(\theta)$ are in $H^1(Q)$ and vanish on $R$ with the variational Dirichlet trace. This follows from the Lipschitz homogeneous maps $z\mapsto |z| f_i(\arg z)$, assigned value zero at the origin. Write $A(v,w)=\int_Q(\nabla v\cdot\nabla w-k^2vw)$ for the real form.

For smooth real periodic $f,g,b$, the real and imaginary parts of the weak Helmholtz identities give
$$
\begin{split}
 A(v_f,v_g)&=\int_{\partial Q}fg\Re(\bar a p)
   +\int_{\rho>0}(f'g'-fg)(\theta)\rho^2|\nabla\theta|^2,\\
 \int_{\rho>0} b'(\theta)\rho^2|\nabla\theta|^2
   &=\int_{\partial Q}b(t)\Im(\bar a p).
\end{split}                                                        \tag{3}
$$
Here the boundary profiles in the first line are evaluated at $t$. Use the products $U(fg)(\arg U)$ and $Ub(\arg U)$ as complex tests. They too are Lipschitz compositions vanishing at zero, so no inner-wall boundary term occurs. Expanding the gradients in the nonzero set proves (3). Sobolev gradients vanish almost everywhere on the zero set. Using $b=b_{ij}$ gives the first term of (1) for $A(v_i,v_j)$.

Let $h_i$ solve the empty regular Dirichlet problem in $Q$ with trace $l_i$ and put $z_i=v_i-h_i\in H^1_0(Q)$. The Helmholtz equation for $h_i$ implies $A(z_i,z_j)=M_{ij}$. On $R^\circ$, $z_i=-h_i$, so each $z_i$ is form-orthogonal to all trials in $H^1_0(R^\circ)$. A comparison-tree path of length $h$ yields $h$ disjoint bounded chambers inside $R^\circ$, all native to one admissible witness $H\subset R$. They supply $3h$ independent nonpositive Dirichlet trials. Every trial vanishes in $H^\circ$, which contains an open ball.

If a real combination $z_f$ lies in this trial space, its regular empty lift $h_f$ vanishes on that ball, hence throughout $Q$. The same combination $v_f$ is then zero in the accessible exterior collar of $R$ near $\partial Q$. On a nonzero fluid ball there the phase takes an interval of values. A constant phase on an open set would extend a real linear relation to infinity, contradicting the traveling-wave incidence. Thus the analytic angular profile $f$ vanishes identically and all its coefficients vanish. This proves independence modulo the tree trials, including for zero eigenvalues of $M$. Min–max on the direct form-orthogonal sum gives (2), since the empty $Q$ is nonresonant. A longest full-list branch has length at least $\lceil\log_2 L\rceil$. The connected subfamily has a branch of length $L_c-1$. [Matching join](../finite-list/finite_list.tex#L2640) · [Connected branch](../finite-list/finite_list.tex#L520)

## A test using the signs of a real quadrature

For a simpler third trace take $f_3(t)=|\cos t|$. Write $u=\Re U$, $v=\Im U$ and use the three functions $u,v,|u|$ before subtracting their empty lifts. Their outer traces are $\Re a,\Im a,|\Re a|$. In the uncorrected matrix the new column and last diagonal entry are
$$
  A(u,|u|)=\int_{\partial Q}|\Re a|\,\Re p,\qquad
  A(v,|u|)=\int_{\partial Q}|\Re a|\,\Im p,\qquad
  A(|u|,|u|)=\int_{\partial Q}\Re a\,\Re p .
$$
These identities follow by using $|u|$ in the weak equations and by $|\nabla |u||=|\nabla u|$ almost everywhere. Subtract the empty Dirichlet-to-Neumann pairings as in (1). The strictly negative eigenvalues of this matrix always count in (2). Indeed a combination of corrected functions with strictly negative energy cannot belong to the chamber trial space, to which it is form-orthogonal. Its nullspace also counts if the three profiles are linearly independent on the phase values attained in the accessible collar. The preceding open-ball argument proves independence in that case.

## All smooth angular profiles have only one unknown energy constant

For any finite-dimensional space of real analytic periodic profiles remove the primitive restriction. Let $\nu$ be the pushforward to the phase circle of $\Im(\bar a p)\,dS$ by $t$. If its total mass is zero, there is a unique mean-zero periodic function $s$ of bounded variation, up to a null set, such that $Ds=-\nu$. By (3) the pushforward of the positive measure $\rho^2|\nabla\theta|^2\,dx$ is exactly $(s+c)\,dt$. The constant $c$ is the total phase energy in this guard divided by $2\pi$. In particular $s+c\ge0$ almost everywhere. The identity follows because a distribution on a circle with zero derivative is constant. The full form matrix is obtained by replacing the term with $b_{ij}$ in (1) by
$$
                 \int_0^{2\pi}(f_i'f_j'-f_if_j)(s+c)\,dt .
$$
For any compatible family the same $c$ must pass (2) for **every** finite-dimensional space of independent analytic profiles. When $R$ is known its exterior field gives $c$ exactly. If a verified candidate $D$ belongs to the family, $R$ contains $D$. Its phase energy is that of $D$ in $Q$, minus the energies of a subset of the bounded native chambers of $D$ that are swallowed by $R$. Thus even when $R$ is unknown the admissible constants for that family lie in a finite set computable from $D$. All tests refer to the same fixed wave. [Chambers swallowed by a join](../finite-list/finite_list.tex#L2640)

The three explicit profiles in (1) do not require $c$. Three is the largest possible dimension of a linear space with this cancellation: the circle form $\int (f'g'-fg)$ has one negative direction, a two-dimensional kernel, and positive form on the higher harmonics. Projection to the constant and first harmonics is injective on any totally isotropic subspace. Other choices for the third profile include $1+\sqrt{2/(j^2-1)}\cos(jt+\beta)$ with any $j\ge2$. The matrices for different choices may be tested simultaneously.

## When the extra test strictly improves the two-phase count

Take a connected verified outer obstacle $W$ with analytic wall and $k^2$ outside its interior Dirichlet spectrum. Its solution has a common continuation to an inner collar. On an inward parallel $\partial Q_\varepsilon$ at distance $\varepsilon$, write $q$ for its original exterior conormal, pulled back from $\partial W$. The trace satisfies $a=-\varepsilon q+O(\varepsilon^2)$ in $C^1$, and $p=q+O(\varepsilon)$ uniformly. Therefore for the explicit profiles
$$
 M_{ij}=-\varepsilon\int_{\partial W}
     |q|^2 f_i(\arg(-q)) f_j(\arg(-q))\,dS+o(\varepsilon).       \tag{4}
$$
The current term is $O(\varepsilon^2)$ and the angular primitives are bounded. The empty lifts' boundary pairing is $O(\varepsilon^2)$ by uniform nonresonance of the parallel domains and the $O(\varepsilon)$ boundary $H^1$ bound on the Lipschitz homogeneous profiles. Dominated convergence gives the radial term also at zeros of $q$.

The Gram matrix in (4) is positive definite. On an open patch where $q\ne0$, its phase cannot be constant on any open subpatch: the corresponding real quadrature would have zero Cauchy data there. Its phase therefore attains an interval. The three independent analytic profiles stay independent on that interval. For small $\varepsilon$ both the ordinary two-phase matrix and (1) are negative definite, with two and three negative eigenvalues respectively. For example, at $N_{Q_\varepsilon}=5$ the ordinary two-phase work bound allows two buried candidates and (2) permits at most one. This compares the two tests; a count obtained from the complete outer domain can also use the three modes of a whole exterior chamber. No rotation, added illumination, or variation of the frequency enters (1) or (2).

There is also a strict exclusion example away from the original wall. In two dimensions take $k=1$ and use the full far field of the sound-soft disk of radius $35/8$ centered at the origin. Its continuation to the circle of radius $59/16$ is single-valued from the entire exterior. The circle encloses one empty Dirichlet eigenvalue below $1$. The ordinary two-phase matrix has one negative and one positive eigenvalue. Each of the two three-function tests above has at least two strictly negative eigenvalues. Hence no matching obstacle, of any admissible shape or number of components, fits strictly inside the smaller circle. This is a comparison of the measured boundary tests at the same circle. The strict inequalities persist for nearby guard radii, since the continued field is smooth on the annular collar and the empty interior problem stays nonresonant. In particular the exclusion also holds for obstacles touching the smaller circle while contained in its closed disk. [Derivation and interval bounds](disk-guard-angular-inertia.md) · [Interval computation](disk-guard-angular-inertia.py)
