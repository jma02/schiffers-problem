# Why changing both central walls cannot finish the four-row construction

The [four-row construction](four-rows-in-one-ball.md) matches a full first pattern and any finite list of linear measurements of a second, with exponentially small remaining error. Here we allow **both central walls** to be chosen again. We also allow arbitrary angular locations, unequal disk sizes on the nearest circle, and very general common material beyond it. We show that a sufficiently good approximation to the two circular inputs prevents exact agreement, even if no extra error is deliberately inserted in the second input.

## 1. Statement

Scale the planar sound-soft problem to $k=1$. Fix two distinct incident plane waves, including the case of opposite directions. Compare
$$
         A_N\cup K_N,\qquad A_N\cup W_N .
$$
Use the [circular crossing](two-prescribed-annulus.md) of orders $1,20$ at $a<b$. Thus $Z_j=c_j J_j+s_jY_j$ with $c_j,s_j$ real of squared sum one and $Z_j(a)=Z_j(b)=0$. Use $j=1,20$ for the first and second prescribed waves respectively. The targets are
$$
 \begin{aligned}
 p_j^0&=(c_j+i s_j)J_j(t)e^{ij\theta},\qquad
 w_j^0=-i s_j H_j^{(1)}(t)e^{ij\theta},\\
 V_j&=p_j^0+w_j^0=Z_j(t)e^{ij\theta}
 \end{aligned}                                                     \tag{1}
$$
in polar coordinates $(t,\theta)$. The central walls are radial graphs converging in $C^2$ to the circles of radii $a,b$, respectively. Fix $L>b^2/a$ large enough for the [first-wave equations](two-prescribed-annulus.md), and $r>L$ with $|Z_1(r)|+|Z_{20}(r)|>0$.

Assume the following.

* The nearest part of $A_N$ consists of $N$ disks with centers $r e^{i\theta_i}$, angular separations at least $c/N$ in circular distance, and small radii $t_i$ on the branch near zero given by
$$
     Y_0(t_i)/J_0(t_i)=-4/m_i,\qquad
     0<m_i\le C/N,\qquad \sum_i m_i\ge c>0 .                     \tag{2}
$$
  Here and below fixed positive constants can change between estimates. In particular $t_i\le e^{-cN}$. The remaining common components lie outside $B_{r+3\eta}$ for some fixed $\eta>0$. Both full obstacles have connected exteriors.
* The total fields for the smaller configuration are bounded uniformly on the free annulus $r+\eta<t<r+2\eta$. This assumption controls illumination from the more distant components. It does not require a small interaction norm there.

Write the total fields between the smaller central piece and the nearest disks as $p_j+w_j$, where $p_j$ is regular at the center and $w_j$ is the outgoing correction of $K_N$ with this input. In particular $p_j$ includes all returns from $A_N$. The decomposition is given by Green representation on separating circles. Define
$$
             E_N=\max_{j=1,20}\|p_j-p_j^0\|_{C(\overline B_L)} .
$$

**Theorem.** If both complete complex far fields agree for every $N$ in such a sequence, then for some finite constant $C_*$ and all sufficiently large $N$,
$$
                    E_N\ \ge\ \exp(-C_*\sqrt{N\log N}).          \tag{3}
$$
In particular no exponentially accurate preparation can give a two-wave match under these assumptions. The lower bound concerns the regular **inputs**. It is not a lower bound on the far-field error.

We first derive the restrictions on the nearest disks, then use all four real equations on the two moving walls. The last section applies the result to the actual arrays, including the choice with zero added perturbation.

## 2. The field at the nearest disks

If (3) fails we can pass to a subsequence with
$$
       E_N\le e^{-U},\qquad
       U/\sqrt{N\log N}\longrightarrow\infty,\qquad U=o(N).        \tag{4}
$$
Indeed take the smaller of $-\log E_N$ and $N^{3/4}$, with the usual convention at zero. Fix a small positive constant $\tau$ and put $T=\lfloor\tau U\rfloor$. All constants in what follows may depend on the fixed geometry.

**Uniform disk estimates.** Write $\Phi=iH_0^{(1)}/4$ as a radial kernel. On the nearest disks let $u_{ji}$ denote the field incident at the center of disk $i$, omitting its own outgoing contribution. There are regular fields $G_j$ bounded on $B_{r+\eta/2}$ such that inside the ring
$$
 p_j=G_j-\sum_i \Phi(\cdot-r e^{i\theta_i})m_i v_{ji}
                     +\text{higher disk orders},\qquad
             v_{ji}=\frac{u_{ji}}{1+i m_i/4}.                     \tag{5}
$$
Here $u_{ji}=O(1)$, and the higher orders have sup norm $O(e^{-cN})$ on $B_{r-1/N}$ and at the centers of other disks, omitting the self term at a center.

Here are details of the bounds. The regular field from beyond the ring is given by the Cauchy data on $t=r+3\eta/2$ using the interior Green formula. These data are bounded by the free annulus hypothesis and interior estimates. All outgoing contributions from inside that contour give zero in this formula. This gives $G_j$. The outgoing $w_j$ is bounded near the ring by the bounded central inputs and continuity of the central scattering map. Thus the input $G_j+w_j$ to the ring as a whole is bounded on a neighborhood of it.

The point matrix on center values has off-diagonal entries $\Phi(x_i-x_l)m_l/(1+i m_l/4)$, where $x_i=r e^{i\theta_i}$, and zero diagonal. After adding the identity its inverse is uniformly bounded in the maximum norm. To see this, suppose there are vectors of maximum norm one with residual tending to zero. Take weak limits on the circle of the measures of weights $m_i$ and of weights $m_i$ times the vector entries. The first limit is a nonnegative measure $\mu$ with bounded density by separation and (2). The second is dominated in variation by $\mu$. The denominators have no effect on these limits. The potentials of the second measures evaluated at the nodes, omitting the self term, converge uniformly there to the potential of the second limit. Indeed angular distances below $h$ cost at most $C h(1+|\log h|)$ by separation and summing the logarithms. Beyond that range use continuous truncation and compactness of the family of translated kernels. The residual now makes the vectors uniformly close at the nodes to a continuous function $v$ of sup norm at least one, and the second limit equals $v\mu$. Consequently $v=-\Phi*(v\mu)$ on the circle. The outgoing potential on the right has continuous trace and a normal derivative jump equal to the real density of $\mu$ times that trace. The imaginary flux identity and Rellich uniqueness give zero outside, hence zero trace, a contradiction. Equivalently one may use the weak Green identity for the single layer with bounded density.

For the disks themselves use the [disk replacement estimate](four-rows-in-one-ball.md), Section 4. In brief, on input disks of radius $\epsilon_0/N$ with sufficiently small fixed $\epsilon_0$, the sums of other monopoles satisfy the same absolute row bound. Center evaluation and formation of these sums in the two possible orders transfer the inverse bound by $(I+JE)^{-1}=I-J(I+EJ)^{-1}E$. Formula (2) matches the monopole exactly. The higher orders cost at most $C N^2 t_i^2$ per disk at distances at least $2\epsilon_0/N$, by the Bessel series on the input disk. Their sum is an exponentially small operator perturbation. For the field on $B_{r-1/N}$ the same estimate applies because $\epsilon_0<1/2$. This proves (5).

**Angular estimates.** Use four labels $j=1,-1,20,-20$, with negative labels meaning the conjugates of the positive fields and coefficients at opposite angular orders. At a node set $v_{-j,i}=\overline{v_{ji}}$ for $j>0$. Use $H_{j,n}=H_n^{(1)}$ for positive labels and $H_n^{(2)}$ for negative ones. Write
$$
 p_j-p_j^0=\sum_m f_{j,m}J_{|m|}(t)e^{im\theta},\qquad
 z=r/b,\quad \lambda=a/b,\quad
 X_{j,l}=z^l J_{l+j}(b) f_{j,l+j}\quad(l\ge T).
$$
The shift $l=m-j$ is the order after removing the factor $e^{ij\theta}$. Let
$$
 M_l=\sum_i m_i e^{-il\theta_i},\quad
 S=\max_{j,i}|e^{-ij\theta_i}v_{ji}-Z_{|j|}(r)|,\quad
 D_{j,l}=\sum_i m_i(e^{-ij\theta_i}v_{ji}-Z_{|j|}(r)) e^{-il\theta_i}.
$$
For any fixed $B>1$, uniformly for $T\le l\le BN$, (5) and the circular addition formula give
$$
 \begin{aligned}
 l X_{j,l}&=g_j(l)\big(Z_{|j|}(r)M_l+D_{j,l}\big)+O(e^{-cT}),\\
 g_j(l)&=-\frac{\operatorname{sign}(j)i}4\,l z^l J_{l+j}(b)H_{j,l+j}(r)
                  \ \longrightarrow\ -\frac{z^{-j}}{4\pi}.       \tag{6}
 \end{aligned}
$$
The field $G_j$ gives geometric decay after weighting by expansion on a circle strictly beyond $r$. For the higher disk orders use their bound at $r-1/N$ and the ratio $z^l J_{l+j}(b)/J_{l+j}(r-1/N)=O_B(1)$. These ratios and limits follow from the fixed-radius Bessel series. The same estimates hold with any larger fixed $B$.

For complex numbers $d_i$ we have
$$
       \sum_{|l|\le BN}\left|\sum_i m_i d_i e^{-il\theta_i}\right|^2
            \le C_B\max_i |d_i|^2 .                              \tag{7}
$$
Majorize the frequency cutoff by twice the triangular weights of the Fejér kernel of order $\lceil 2BN\rceil+2$. Its absolute value at angular distance $s$ is at most $C_B N/(1+N^2s^2)$, so every row sum on the nodes is at most $C_B N$ by separation. Use $m_i\le C/N$. In particular the norm in (7) before squaring is $O_B(S)$ for $D_{j,l}$.

For integers $T\le K\le BN$ put
$$
                   P_K=K\sum_{j,\ T\le l\le K}|X_{j,l}|.
$$
We claim
$$
                   S\le C_B\left(\frac{P_K}K+\frac{\log N}K\right).
                                                                    \tag{8}
$$
To see this, evaluate on the circle $t=r$ the angular sum of $p_j-p_j^0$ truncated to $|m-j|\le K$, continuing each regular harmonic separately. For $|m-j|<T$ the result is exponentially small in $U$ by (4) and the bound $C(r/L)^{|m|}$ for continuation of one harmonic from $B_L$, with finitely many small orders treated separately. Choose $\tau$ small enough for this estimate. The remaining orders cost at most $C P_K/K$ by the fixed-radius ratios and conjugation. Also $w_j-w_j^0=O(e^{-U})$ near the ring by the analytic central-wall parametrization recalled below.

This finite sum computes the incident values in (5) up to $O_B(\log N/K)$. In fact the coefficients at the circle of the kernel from a point on it are $(i/4)J_{|m|}(r)H_{|m|}^{(1)}(r)=1/(4\pi |m|)+O(|m|^{-2})$ at large orders. This follows by letting the observation radius increase to $r$ in the addition formula, using the integrable logarithm. Off the diagonal the omitted series costs $C/(K s)$ at angular distance $s$, by summation by parts. The fixed shift of the cutoff changes this by at most $C/K$. Summing with (2) costs $O(\log N/K)$. The included self sum costs $O((1+\log K)/N)$. Higher disk orders are exponentially small at other nodes, and also in the finite continued sum by the $r-1/N$ estimate. The regular field $G_j$ has a geometric tail. Finally $v_{ji}-u_{ji}=O(1/N)$. This proves (8), including the omission of the actual self field. In particular, using cutoff $T-1$ and only (4) gives $S=O(\log N/T)$.

## 3. The two walls at high angular orders

Equality of both complete patterns implies equality of both outgoing central corrections for each input $p_j$. Indeed the totals coincide by Rellich uniqueness outside the larger obstacle. Their regular and outgoing parts on a separating annulus are unique, since an entire outgoing wave is zero.

We use the local parametrization explained in [Section 2 of the quadratic calculation](quadratic-obstruction-to-distant-arrays.md). Here are the properties needed. By [continuation through the inner wall](continuation-through-the-inner-wall.md), the first common outgoing wave is close in the interior trace norm of the [one-wave equations](two-prescribed-annulus.md), Section 5. Those equations give the two walls as real analytic functions of the first input and one real scalar. At the reference input varying the scalar moves both radii along the order-one curve. The order-20 outgoing difference has nonzero derivative along this curve at the reference, by the Wronskian for the disk multiplier and transversality of the two curves. Fix one real component after a constant phase rotation with nonzero derivative. Setting this component to zero gives a real analytic choice of the scalar as a function of both inputs. Consequently any nearby exact pair occurs in this chart. The first outgoing waves coincide throughout the chart. For the second wave we only impose equality of the remaining coefficients at an actual match.

The log displacements $h_s$ of the two walls, written $t=s\exp h_s$ for $s=a,b$, and the outgoing traces on fixed reporting circles of radii $s'>s$ sufficiently close to $s$ depend real analytically on the inputs in $C(\overline B_L)$. For the traces this follows also from [analytic dependence of the layer equation](escaping-arrays-and-diffraction.md). In particular their departures from (1) are $O(e^{-U})$. The chart commutes with rotations of the inputs $p_j(t,\theta)\mapsto e^{-ij\alpha}p_j(t,\theta+\alpha)$ by uniqueness and the invariant choice of scalar. Thus in all Taylor products the shifted orders add, and the walls use ordinary orders. Complexify the real Taylor maps, with the negative labels as independent conjugate variables.

Fix $B$ and consider positive shifted orders $T\le l\le BN$. We will use the Taylor terms in which **every input has shifted order at least $T$**. For this selection multiply each resulting coefficient of order $l$ by $z^l$ at $b$ and by $(\lambda z)^l$ at $a$, transporting outgoing Taylor coefficients to their corresponding circles. Denote the selected, weighted log displacements by $H_b,H_a$ and the outgoing perturbation traces by $Y_b,Y_a$. These are finite sums, since at order $l$ at most $l/T$ selected factors can occur. Put $n=l+j$ and
$$
 \begin{aligned}
 X^b_{j,l}&=X_{j,l},&
 X^a_{j,l}&=\lambda^l\frac{J_n(a)}{J_n(b)}X_{j,l},\\
 A^s_j&=s Z'_{|j|}(s),&
 D^H_{j,l}&=\lambda^{-l}\frac{H_{j,n}(b)}{H_{j,n}(a)} .
 \end{aligned}
$$
Here $D^H$ acts diagonally. In particular $X^a_{j,l}=O(\lambda^{2l})X_{j,l}$ and $D^H_{j,l}\to\lambda^j$.

On these orders we claim
$$
 \begin{aligned}
    Y_b&=D^H Y_a+O(e^{-cU}),\\
    0&=X^s+Y_s+A^s H_s+Q_s,\qquad s=a,b .                         \tag{9}
 \end{aligned}
$$
The first error is coefficientwise. In the second identity $Q_s$ consists of all terms of degree at least two in the displayed trace and displacement variables from evaluating the fields on $s\exp h_s$. Explicitly, use the Taylor series in $h$ of $Z_{|j|}(s e^h)$ and of the normalized radial functions
$$
         J_n(s e^h)/J_n(s),\qquad H_{j,n}(s e^h)/H_{j,n}(s)
$$
multiplying the regular and outgoing perturbations, respectively. Multiply series by convolution of the shifted orders and discard orders above the cutoff. This second identity is exact for the selection. Indeed with finitely many input harmonics, each Taylor coefficient of a physical outgoing trace can be computed recursively by solving on the disk with boundary value supplied by expansion of the zero trace. These are finite Hankel sums defined on a collar of the circle. At each fixed degree the resulting partial sum has boundary residual of the next degree on the moving graph, so boundedness of the exterior solution map gives the correct coefficients on the reporting circle. Polarization gives the same identities for individual complexified arguments. This calculation concerns Taylor coefficients only and does not expand the actual scattered field through a moving wall.

**Proof of the first line of (9).** We give the estimates because the number of retained Taylor degrees need not stay bounded. Put $k_0=\lceil D N/U\rceil$ for a sufficiently large fixed $D$. Choose $D$ so $k_0 T>BN$ and so the Taylor remainder $O((C e^{-U})^{k_0+1})$ at the reporting circles stays exponentially small in $N$ after transport and weighting through order $BN$. This is possible since the cost is at most $\exp(C_B N)$ by the fixed-radius Hankel ratios. At the same cost we may truncate the input harmonics to shifted orders of absolute value at most $D' N$ for sufficiently large fixed $D'$. Indeed (5) gives a uniform bound on a fixed larger disk than $B_L$ and hence a geometric tail on $B_L$. The chart is locally Lipschitz. Retained positive terms of interest are unchanged by the truncation if $D'>B$.

For clarity we bound individual Taylor products of degree $k\le k_0$ on these finitely many inputs. At any intermediate shifted order $l$, including negative ones, use the same weights $z^l,(\lambda z)^l$. For a specified tuple of $k$ input harmonics the weighted graph and outgoing trace coefficients at the reference walls are bounded by
$$
               (C N)^{C k}
               \begin{cases}
                 1,&\text{all input orders are at least }T,\\
                 e^{-cU},&\text{at least one is below }T .
               \end{cases}                                        \tag{10}
$$
We detail the estimate.

* For an output order $l$ below a fixed sufficiently large positive integer $l_0$, use the analytic Taylor bound on the graph and on the reporting circle, applied to the individual harmonics of norm at most $C e^{-U}$ each. For negative $l$, transport is absorbed by the decreasing weights by choosing $s'/s$ smaller than both $z$ and $\lambda z$, which are strictly greater than one. Bounded orders only cost a fixed factor. The multilinear coefficients may be bounded by $(Ck)^{Ck}$ times the product of input norms by polarization. Fixed shifts in the Hankel orders change only the constants.
* At positive orders $l\ge l_0$ the linear regular traces in the two wall equations are bounded after weighting by (5)–(6) and the Bessel ratios, up to order $D'N$. For $l<T$ they are $O(e^{-cU})$ by (4) and small $\tau$. This includes the low-order estimate needed at the leaves of a product.
* At any output $l\ge l_0$ solve the two first-wave rows $j=1,-1$ on both circles for the displacements and the first outgoing traces. Their outgoing equality holds identically in the chart at **each Taylor degree**. Eliminating the traces leaves the columns $A^b,-D^H A^a$ restricted to those two rows. They have uniformly bounded inverse since their limiting rows are $(A^b_1,-\lambda^{\pm1} A^a_1)$, with nonzero derivatives. Then use the individual boundary equations to recover the second outgoing traces. This step does not use second-wave equality for any separate Taylor product.
* In this recursion all other terms are products of lower degrees. The weights multiply exactly, even for mixed signs. For the radial expansion of a perturbation of absolute order $n$ the coefficient of $h^p$ is bounded by $(C(1+n))^p$ for $p\ge1$ on the high orders, with an overall fixed factor allowed. Indeed on $|h|\le c/(1+n)$ the normalized Bessel and Hankel functions are uniformly bounded by their fixed-argument series on a small complex neighborhood, followed by Cauchy's estimate. At the finitely many low orders where $J_n(s)=0$, use the original regular harmonic with its coefficient bounded from $B_L$, without division. Hankel functions have no positive real zeros. The base functions in (1) have ordinary analytic Taylor bounds.
* To count the cost, expand recursively, stopping at a low output or an input leaf. Every nonlinear vertex uses at least two factors. A vertex with $p$ graph factors costs at most $(C(1+k_0D'N))^{p+1}$ including the bounded linear solve. The sum of the numbers of children over such a tree is at most $2k-2$. The number of trees, row choices and allocations of $k$ labeled leaves is at most $(Ck)^{Ck}$, for example by listing vertices, their parents and their labels. A stopped low output involving $q$ leaves costs at most $(Cq)^{Cq}e^{-qU}$ up to a factor $C^q$. Any input below $T$ therefore supplies an exponentially small factor either at its leaf or inside such a stopped output. This proves (10).

There are at most $(CN)^{Ck_0}$ terms after summing over input orders and degrees. By (4), $k_0\log N=o(U)$. Thus all products omitted from the selection contribute $O(e^{-cU})$ after weighting. Applying the actual outgoing equality at the two reporting circles now gives the first line of (9). In passing from the inner weighted trace to the outer one the additional multiplier is $D^H$, uniformly bounded for $l\ge T$. This finishes the justification of (9).

## 4. Recovering the disk moments from the four equations

Eliminate $Y_a,Y_b$ in (9) and use (6). The three columns on $H_{b,l},H_{a,l},M_l/l$ approach
$$
          A^b,\quad -(\lambda^j A^a_j)_j,\quad
                        -\frac1{4\pi}(z^{-j}Z_{|j|}(r))_j .        \tag{11}
$$
The exact third column includes the factor $1-D^H_{j,l}\lambda^l J_{l+j}(a)/J_{l+j}(b)$ and $g_j(l)$ in place of its limit.

These columns have rank three. To see this set $x=\log z$ and $y=-\log\lambda$, so $x>y>0$. If the last vector without its constant factor belongs to the span of the first two, write
$$
   e^{\mp j x} Z_j(r)=u A^b_j+v e^{\mp j y} A^a_j,\qquad j=1,20 .
$$
If $v=0$, subtraction forces both values of $Z$ to vanish. Otherwise, eliminating $Z_j(r)$ gives
$$
          u/v= -\frac{A^a_j}{A^b_j}
                     \frac{\sinh(j(x-y))}{\sinh(jx)} .
$$
The two right sides have opposite signs by the interior zero counts of the crossing. Thus (11) gives uniformly bounded left inverses for all $l\ge T$.

Fix $T\le K\le BN$. For $0\le t\le1$ multiply all terms at shifted order $l$ in (6) and (9) by $t^l$. In the following norm sum over $T\le l\le K$ and all rows where applicable. Write $W(t)$ for $K$ times the sum of absolute values after this multiplication of
$$
            H_b,\ H_a,\ Y_b,\ Y_a,\ X,\ (M_l/l)_l .
$$
For $W(t)$ below a sufficiently small fixed constant, (9) gives
$$
        K\sum_{s,j,l}t^l |(Q_s)_{j,l}|\le C W(t)^2 .              \tag{12}
$$
Indeed convolution has product constant one in the sum norm. Radial coefficients of degree $p$ cost at most $C(CK)^p$ on these orders by the preceding Cauchy estimate. They multiply $p$ graph factors and one perturbation trace. The base radial series has bounded coefficients of size $C^{p+1}$ and its nonlinear terms start at degree two. The additional factor $t^l$ preserves every product. Summing the geometric majorants gives (12).

Apply the left inverse above and recover the traces from (9), and $X$ from (6). By (7) and Cauchy-Schwarz,
$$
        K\sum_{j,\ T\le l\le K}|D_{j,l}|/l \le C_B K S/\sqrt T .
$$
Thus whenever $W(t)$ is sufficiently small,
$$
           W(t)\le C_B\big(W(t)^2+K S/\sqrt T+ e^{-cT}\big).       \tag{13}
$$
All polynomial factors in the exponential errors have been absorbed by decreasing $c$. Since $W$ is continuous and $W(0)=0$, if $K S/\sqrt T=o(1)$, it cannot reach a fixed small value for which the quadratic contribution in (13) is less than half that value. Evaluating at $t=1$ gives
$$
        P_K+ K\sum_{T\le l\le K}|M_l|/l
                 \le C_B\big(K S/\sqrt T+ e^{-cT}\big).           \tag{14}
$$

Initially $S\le C\log N/T$ by (8). Take $K=\min(\lfloor BN\rfloor,\lfloor T^{5/4}\rfloor)$. Then $KS/\sqrt T=o(1)$ and (14) applies. Substitution into (8) gives $S\le C_B\log N/K$ after absorbing $C_B S/\sqrt T$. Increase $K$ by a factor $T^{1/4}$ at each step up to $\lfloor BN\rfloor$, rounding down. Each time the same smallness test holds because $\log N/T^{1/4}\to0$. Only a bounded number of steps is needed since $T/\sqrt{N\log N}\to\infty$. Consequently for **each fixed** $B>1$,
$$
                       \sum_{T\le l\le BN}|M_l|=o(1).             \tag{15}
$$

Finally take $J=\lfloor BN\rfloor$. Positivity of the Fejér kernel and positivity of the masses imply
$$
 \sum_{|l|\le J}\left(1-\frac{|l|}{J+1}\right)|M_l|^2
         \ge (J+1)\sum_i m_i^2
         \ge B\left(\sum_i m_i\right)^2 .
$$
The contribution of $|l|<T$ is bounded by a fixed constant **independent of $B$**, by (7) with cutoff $2N$ and $d_i=1$. By (15) all remaining terms tend to zero for fixed $B$. Choosing $B$ large enough contradicts (2). This proves (3).

## 5. Consequence for four rows of real disks

Use the actual arrays of the [four-row proof](four-rows-in-one-ball.md) with sufficiently small fixed row strength and preparation tolerance, before translation, with $N$ points per row, and any fixed compact family of polynomial perturbations there with $\delta=O(e^{-cN})$, including $\delta=0$. Take $r=r_1$. The rank condition on the four radii there ensures the required nonvanishing at $r$. The other components are separated from this circle, and (2) follows from the mass bounds in that construction.

**Corollary.** For these arrays no choice of two central walls converging in $C^2$ to the reference circles gives equality of both full patterns along an infinite sequence. This includes the arrays constructed to match the prescribed finite measurements.

To check that the theorem applies, the disk estimates in Sections 1–4 of that proof give a uniform field bound on a closed free subannulus between the first and second rows for bounded outgoing input from the center. The monopole sums there have separated kernels and bounded total mass. The far subsystem and the effective row equation have uniformly bounded inverses. The higher disk orders tend uniformly to zero there. For nearby central pieces the outgoing responses are uniformly bounded by the small return norm and the central scattering bounds.

For clarity we verify (4) if an exact match were possible. Let $B_j^N$ be the regular background for the plane wave, and $T^N$ the return map on central outgoing waves. Equation (10) of the four-row proof gives
$$
       \|B_j^N+T^N w_j^0-p_j^0\|_{C(\overline B_L)}\le C e^{-cN}.
$$
The actual input is $p_j=B_j^N+T^N w_j$. First $p_j\to p_j^0$ follows by $w_j=S_{K_N}p_j$, continuity of the isolated central scattering operator $S_{K_N}$ at the disk and the uniform smallness of $T^N$. Indeed $S_{B_a}p_j^0=w_j^0$ and $I-T^N S_{K_N}$ has bounded inverse. Under an exact match the chart of Section 3 then gives $\max_j\|w_j-w_j^0\|\le C_0 E_N$ in outgoing Cauchy norm. Require the return norm in the construction to be below $1/(2C_0)$, possible by choosing the fixed row strength and preparation tolerance small enough. The chart constant depends only on the fixed central problem. It follows that $E_N\le 2C e^{-cN}$, contrary to (3).

**What worked.** A single high order can miss a nonuniform set of disks completely. Summing over an interval of orders detects their positive masses. The four equations recover those moments even after the two wall displacements are allowed, and the estimate at the disk centers improves as the controlled interval grows.

**Where this stops.** A separated nearest row of nonvanishing total mass and rapid convergence to the two circular inputs are essential hypotheses of this argument. Several rows whose radii coalesce, or configurations with no such circular preparation, are not covered. The obstruction concerns exact agreement. It is consistent with the small positive error of the four-row construction.

[Finite checks](check_discrete_ring.py) examine the three columns, the positive moment estimate and the row trace approximation.
