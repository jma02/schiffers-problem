# Signed phase flux in scattered-field excursions

Fix an admissible $C^1$-Dini physical sound-soft obstacle $D$ for the incident wave $p=e^{ikd\cdot x}$ in dimension $n\ge2$. Write $U=p+w$ for the native total field in its connected exterior $E_D$. On $U\ne0$ put

$$
 \rho=|U|,\qquad J=\operatorname{Im}(\overline U\nabla U),\qquad
 \nabla\theta=J/\rho^2 .
$$

Here $\theta$ is the circle-valued phase of $U$. Let $C$ be a bounded connected component of $\{U\ne0\}\cap E_D$. Its two real quadratures are independent, $U|_C\in H^1_0(C)$, and $U$ tends continuously to zero on $\partial C$. These are the native nonzero chambers of the [finite-list theorem](../finite-list/finite_list.tex). Write

$$
 T_C=\int_C \rho^2|\nabla\theta|^2\,dx,\qquad
 g_C\mathbb Z=(U/|U|)_*H_1(C;\mathbb Z)\subset\mathbb Z.
$$

The generator $g_C$ is chosen nonnegative. In fact $T_C>0$ and $g_C\ge1$. If the periods vanished, the phase would admit a real lift. Test $\operatorname{div}J=0$ against $\arctan(\theta)\chi(\rho/\epsilon)$, where $\chi$ is zero up to one and one above two. The cutoff error tends to zero, since $|J|\le\rho|\nabla U|$, $|\nabla\rho|\le|\nabla U|$, and $\int_{C\cap\{0<\rho<2\epsilon\}}|\nabla U|^2\to0$. Dominated convergence gives $\int_C\rho^2|\nabla\theta|^2/(1+\theta^2)=0$. A constant phase on an open chamber contradicts independence of the two physical quadratures by unique continuation to infinity. The same independence proves $T_C>0$.

## A spatially varying choice of phase

Let $H$ be any single-valued real $C^1$ function on a neighborhood of $\overline C$. The phase $\phi=\theta-H\pmod {2\pi}$ has the same period subgroup as $\theta$. Choose a lift $\widehat\phi:C\to\mathbb R/(2\pi g_C\mathbb Z)$. For the signed density

$$
 q_H=J\cdot(\nabla\theta-\nabla H)
$$

one has on the lifted circle

$$
 (\widehat\phi)_*(q_H\,dx)=\frac{T_C}{2\pi g_C}\,ds. \tag{1}
$$

Indeed $q_H\in L^1(C)$, by the energy estimate above and boundedness of $\nabla H$. For every smooth periodic $b$, test current conservation against $b(\widehat\phi)\chi(\rho/\epsilon)$. The product has compact support in $C$, and its cutoff error is bounded by a constant times the vanishing energy integral above. Thus the pushforward annihilates $b'$ and is a constant multiple of arc length. Using $H\chi(\rho/\epsilon)$ in the same argument gives $\int_C J\cdot\nabla H=0$, which fixes the positive constant in (1). Bounded $H,\nabla H$ on $C$ suffice for this proof. A circle-valued gauge with nonzero periods can change the conclusion. Choosing the native phase itself makes the relative phase constant.

Take an open angular interval $I\subset S^1$ of length $0<|I|<2\pi$. For any connected component $B$ of $\phi^{-1}(I)\cap C$, define

$$
 c_B=\frac1{|I|}\int_B q_H\,dx.
$$

The pushforward from this individual component to $I$ is $c_B\,ds$. For $b\in C_c^\infty(I)$ use the same cutoff test on $B$, extended by zero elsewhere in $C$. This extension is locally an $H^1$ test because away from $\rho=0$ membership in $B$ is locally constant wherever the angular value is in $I$, and $b$ vanishes near both endpoints. The cutoff removes all remaining boundary points. The pushforward therefore annihilates compactly supported derivatives on $I$, and its mass fixes its density.

The interval has $g_C$ preimage intervals on the lifted circle. Each $B$ belongs to one of them. For each of the $g_C$ resulting groups,

$$
 \sum_{B\text{ in the group}}c_B=\frac{T_C}{2\pi g_C}>0. \tag{2}
$$

There are at most countably many components, since these are disjoint open sets in Euclidean space, and $\sum_B|c_B|\le |I|^{-1}\int_C|q_H|<\infty$. Thus every group contains at least one strictly positive component. Positivity in (1) and (2) persists for every real gauge above. Individual $c_B$ can have either sign for the chamber equation with such gauges. For instance, in a circular annulus take the first radial Dirichlet profile of angular order one, $U=f(r)e^{it}$ with $f>0$ inside. For $H=M\sin t$, $M>1$, a small interval about zero has a preimage sector around $t=0$ on which $1-M\cos t<0$, and $q_H=f(r)^2(1-M\cos t)/r^2<0$. This example concerns the Dirichlet chamber equation.

## Counting from the scattered field of one physical reference

Use $H=kd\cdot x$, let $z=\bar p w$, and choose $I=(\pi/2,3\pi/2)$. The entire excursion region in the exterior is the bounded open set

$$
 A_D=\{x\in E_D:\Re z(x)<-1\}.
$$

Indeed $1+z=\bar p U$ and $w\to0$ uniformly at infinity. Every component $B$ of $A_D$ lies in a single native nonzero chamber and has $|w|>1$. Its flux uses only the scattered field and its first derivatives there. With $j_z=\operatorname{Im}(\overline{1+z}\,\nabla z)$,

$$
 c_B=\frac1\pi\int_B\left(kd\cdot j_z+\frac{|j_z|^2}{|1+z|^2}\right)dx. \tag{3}
$$

Let $N_+(D)$ count the components of $A_D$ with $c_B>0$ outside the common unbounded nonzero chamber $\mathcal A_F$. One may count all positive components for a weaker test. Applying (2) separately on each bounded chamber gives

$$
 b(D)\ \le\ \sum_{C\text{ bounded}}g_C\ \le\ N_+(D). \tag{4}
$$

The same proof applies to any subinterval of the opposed semicircle, using the corresponding subset of $A_D$. One may take the infimum of the resulting counts. An infinite count is allowed. The test requires the exact scattered field of the specified reference, whose exterior may include pockets hidden from another candidate.

For a verified $D$, the number of distinct connected matches protruding outside $D$ is at most $N_+(D)-\sum_C(g_C-1)$ when $N_+(D)$ is finite, by the reference-marks theorem and (4). If $N_+(D)=0$, every matching obstacle, including every disconnected one, is contained in $D$. For a nested pair $D\subsetneq W$, the exterior excursion components of $W$ survive unchanged for $D$, since a path in the excursion cannot cross the zero trace of $U_D$ on $\partial W\cap E_D$. Each bounded chamber of $D$ in the difference supplies at least its period generator in additional positive components, distinct from all the surviving ones.

For a full finite list of size $L$, at least one inclusion-minimal physical reference $D$ satisfies

$$
 \lceil\log_2 L\rceil+\sum_{C\text{ bounded in }E_D}(g_C-1)\le N_+(D).
$$

If the list has $L_c>0$ connected members, one of those satisfies the same inequality with $L_c-1$ in place of $\lceil\log_2L\rceil$. These are applications of the finite-list witness theorem. A budget measured on one arbitrary reference bounds its protruding connected rivals. A uniform budget over the possible witnesses gives the full-list bound.

Finally (1) also gives a derivative cost confined to the same excursion. The integral of $q_H$ over $A_D\cap C$ is $T_C/2$. Since $\rho|\nabla\phi|\le|\nabla(\bar p U)|=|\nabla z|$, Cauchy--Schwarz yields

$$
 \int_{C\cap A_D}|\nabla(\bar p w)|^2\,dx\ \ge\ T_C/4.
$$
