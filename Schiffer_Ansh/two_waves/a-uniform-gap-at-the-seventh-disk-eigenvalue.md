# A uniform gap at the seventh disk eigenvalue for two prescribed waves

Let $\alpha=j_{3,1}$ be the first positive zero of $J_3$. Thus
$$
                    6.38016189<\alpha<6.38016190 .
$$

**Theorem 1.** There is an absolute $\eta>0$ with the following property in the plane. Fix $k>0$ and any two distinct incident directions in advance, including opposite directions. If two sound-soft obstacles are contained in a common disk of radius $R$ with
$$
                             kR\le\alpha+\eta,                      \tag{1}
$$
then equality of both full complex far fields implies equality of the obstacles. We assume bounded nonempty open solids with $C^2$ boundary and connected exterior. They may be disconnected.

More locally, if distinct obstacles match, write $G$ for the unbounded component of their common exterior. **Every nonempty connected component of either individual exterior outside $\overline G$** must have enclosing radius greater than $(\alpha+\eta)/k$. Thus it suffices to fit just one such region into the disk in (1), even if there are arbitrarily large common components elsewhere. For a strictly nested pair with a connected gap, it suffices to enclose the gap.

The surplus $\eta$ is uniform but this proof gives no numerical value for it. In particular (1) is effective up to and including the exact endpoint $kR=j_{3,1}$. This is a bound on a common enclosure or a region of disagreement. It does not impose a radius bound on the true obstacle alone while allowing the other obstacle to extend arbitrarily far beyond it.

## 1. A spectral statement independent of scattering

Write $B$ for the open unit disk and $\lambda_j(C)$ for the Dirichlet eigenvalues, with repetitions, on a bounded nonempty open set $C$, using $H^1_0(C)$. We use real functions.

**Theorem 2.** Put $L=\alpha^2$. There exists $\delta>0$ such that for every nonempty open $C\subseteq B$,
$$
               \lambda_7(C)\le L+\delta
                       \quad\Longrightarrow\quad
               \lambda_5(C)\le L-\delta .                           \tag{2}
$$
No boundary regularity, connectedness or hole count is required. The index five in (2) cannot be increased to six, even for connected open subsets of $B$.

**Deduction of Theorem 1.** If the two obstacles are different, at least one of the stated components $C$ exists, by an open material difference. The [four nodal domains theorem, Section 1](four-nodal-domains.md) gives four independent real Dirichlet eigenfunctions of $C$ at $k^2$ and a real combination with at least four nodal domains. These come from the real and imaginary parts of the two total fields. The theorem applies to each such $C$, including at wall contacts.

For clarity, let $p$ be the number of eigenvalues strictly below $k^2$. If $p\le2$, use three of the nodal domains and restrict the combination separately to each, extending by zero. These pieces belong to $H^1_0(C)$ by truncation and have quotient $k^2$, also on their span. Choose a nonzero member orthogonal to the $p$ lower eigenfunctions. By the spectral expansion it must be a $k^2$ eigenfunction. It vanishes on the fourth domain, contradicting interior unique continuation on connected $C$. Hence $p\ge3$, and the multiplicity is at least four.

If $C$ fits in a disk of radius $R$, translate and scale it to $C'\subseteq B$. Its eigenvalue $(kR)^2$ therefore satisfies
$$
                     \lambda_7(C')\le(kR)^2,\qquad
                     \lambda_7(B)=\lambda_8(B)=L .                 \tag{3}
$$
Choose $\eta>0$ so that $(\alpha+\eta)^2\le L+\delta<\lambda_9(B)$, shrinking $\delta$ if necessary. Under (1), monotonicity and the fourfold multiplicity imply $p+4\le8$, hence $3\le p\le4$. It follows that $\lambda_5(C')=\lambda_7(C')=(kR)^2\ge L$, contradicting (2). If both obstacles fit in the same disk, the outside of the disk belongs to $G$, so every $C$ fits as well.

## 2. Proof of the spectral gap

We need two facts about the disk. We verify the counts in Section 3.

* There are exactly six levels below $L$, counted with multiplicity. The eigenspace at $L$ consists of the rotations and scalar multiples of $J_3(\alpha r)\sin(3\theta)$.
* A unit circular sector of angle $m\pi/3$ with $1\le m\le5$ has exactly $m$ levels at or below $L$.

Suppose (2) fails. Then there are $C_n\subseteq B$ such that
$$
        \lambda_7(C_n)\longrightarrow L,\qquad
        \lambda_5(C_n)\longrightarrow L .                          \tag{4}
$$
Indeed take $\delta=1/n$ in the failed implication and use monotonicity for the seventh level. Choose orthonormal first seven eigenfunctions $u_{1,n},\ldots,u_{7,n}$ of $C_n$ and extend by zero. Along a subsequence they converge weakly in $H^1_0(B)$ and strongly in $L^2(B)$ to an orthonormal system $u_1,\ldots,u_7$. Its span $S$ satisfies
$$
   Q(v,v)\le0\quad(v\in S),\qquad
   Q(v,w)=\int_B(\nabla v\cdot\nabla w-Lvw),                        \tag{5}
$$
by weak lower semicontinuity applied to every fixed combination.

Choose a unit member $\phi$ of $S$ orthogonal to the six lower disk modes. By (5) and the disk spectral expansion it is a disk eigenfunction at $L$. Rotate so that
$$
                   \phi=c_0 J_3(\alpha r)\sin(3\theta),\qquad c_0>0 .
$$
Use the same coefficients in the seven approximating functions to obtain $\phi_n$. The energies of $\phi_n$ tend to $L$ by (4), lower semicontinuity and $\|\phi\|_2=1$. Thus $\phi_n\to\phi$ **strongly** in $H^1_0(B)$.

**The six sector functions.** Number the six open sectors between consecutive zero rays cyclically. Write $\psi_j$ for the restriction of $\phi$ to sector $j$, extended by zero with its original sign. Since each piece is a Dirichlet mode in its own sector,
$$
                        Q(\psi_i,\psi_j)=0\qquad(1\le i,j\le6).
$$
All six pieces can be approximated strongly in $H^1_0(B)$ by functions of $H^1_0(C_n)$. Indeed take their respective signs times
$$
                         (|\psi_j|-|\phi_n-\phi|)_+ .               \tag{6}
$$
The function in (6) is bounded by $|\phi_n|$. For the membership assertion, take the minimum of the nonnegative function in (6) with the absolute values of compactly supported smooth approximations of $\phi_n$ in $C_n$, with $n$ fixed. The minima have compact support in $C_n$ and converge in $H^1$ to (6). We used continuity of absolute value and positive part in $H^1$, which follows from the weak chain rule and vanishing of the gradient almost everywhere on a zero set. The same continuity proves the strong convergence as $n$ varies, after restoring the sector signs.

**At least two rays have zero trace for the whole space $S$.** Suppose instead that there are five distinct open rays between the sectors on each of which some member of $S$ has nonzero trace. Label those rays by $l=1,\ldots,5$. For each choose $v_l\in S$ with such a trace and a smooth cutoff $\chi_l$ compactly supported in a small interior neighborhood meeting only that ray, away from its endpoints. We can arrange
$$
       b_l=\int_{\text{ray }l}\chi_l v_l\partial_{\nu}\phi\,ds\ne0
$$
using the normal out of one of the two adjacent sectors. Indeed the radial Bessel factor is strictly positive there and the angular derivative of the sine is nonzero. The trace is locally in $L^2$ and smooth test functions on a compact subinterval distinguish it from zero. Put $g_l=\chi_l v_l$. Taking the same linear combinations of the original seven modes and multiplying by $\chi_l$ gives approximations $g_{l,n}\in H^1_0(C_n)$ converging weakly in $H^1_0(B)$ and strongly in $L^2(B)$.

If ray $l$ separates sectors $i,j$ in the order used for its normal, integration by parts within these sectors gives
$$
        Q\left(\sum_h a_h\psi_h,g_l\right)=b_l(a_i-a_j).            \tag{7}
$$
The five differences are independent. Deleting any one edge of a cycle of six sectors leaves a path along which arbitrary successive differences can be prescribed. We may therefore choose five linear combinations $w_i$ of the six pieces such that $Q(w_i,g_l)=\delta_{il}$, and use (6) for corresponding strong approximations $w_{i,n}$.

The matrix of $Q$ on the $w_{i,n}$ tends to zero. The mixed matrix with the $g_{l,n}$ tends to the identity by strong against weak convergence. The matrix on the $g_{l,n}$ is bounded. Thus for some fixed sufficiently small $\epsilon>0$ the five functions
$$
                          w_{i,n}-\epsilon g_{i,n}
$$
give a negative definite matrix bounded above by $-\epsilon I$ for all sufficiently large $n$. In fact its three contributions are $o(1)$, $-2\epsilon I+o(1)$ and $O(\epsilon^2)$. Their $L^2$ Gram matrices are uniformly bounded above. The min–max principle yields $\lambda_5(C_n)\le L-c_1$ for some $c_1>0$, contradicting (4).

**The count after the cuts.** Choose any two of the zero-trace rays just proved. They split the disk into sectors of angles $m\pi/3$ and $(6-m)\pi/3$ for some $1\le m\le5$. Every member of $S$ restricts to $H^1_0$ in both sectors by the trace characterization on Lipschitz domains. This includes an angle greater than $\pi$. The two spectra together have exactly six eigenvalues counting multiplicities at or below $L$. But (5) gives seven independent functions of quotient at most $L$ on their direct sum. This contradiction proves (2).

## 3. Spectral counts and the role of the fifth eigenvalue

Separation of variables gives frequencies $j_{\nu,l}$ for the disk, where $\nu=0,1,\ldots$ and $l\ge1$, with two angular modes for each positive $\nu$ and one for zero. The sector of angle $m\pi/3$ has one angular sine for each $\nu=3q/m$, $q=1,2,\ldots$. In both cases the radial equation is
$$
       -(rR')'+\frac{\nu^2}{r}R=\lambda rR,\qquad R(1)=0 .
$$
Finite energy at the center selects $J_\nu(\sqrt\lambda r)$. The radial levels for each fixed index increase strictly with $\nu\ge0$ by min–max, since the extra potential in the quotient is bounded below by the difference of the squared orders on $0<r<1$.

Here are details of the numerical inequalities needed. Put $x_-=6.38016189$, $x_+=6.38016190$. For $y=x^2/4$ the normalized series
$$
 H_\nu(y)=\sum_{l=0}^\infty\frac{(-y)^l}{l!(\nu+1)\cdots(\nu+l)},
 \qquad H_\nu'=-H_{\nu+1}/(\nu+1)
$$
has the sign of $J_\nu(x)$ for $x>0$. At $x_+$ the signs in increasing order are

| Orders | Signs |
|---|---|
| $0,1,\ldots,10$ | $+,-,-,-,+,+,+,+,+,+,+$ |
| $3/5,3/5+1,\ldots,3/5+10$ | $-,-,-,+,+,+,+,+,+,+,+$ |

Also the sign for order three at $x_-$ is positive. The [rational check](check_seventh_disk_level.py) bounds each series between its sums through terms 31 and 32, counting the constant as term zero. For $\nu\ge10$ the alternating estimate $H_\nu\ge1-y/(\nu+1)>0$ holds on the entire interval. Descending in steps of one using the derivative identity proves positivity throughout for orders at least four in the integer list and at least $3/5+3$ in the second list. The next order down has exactly one zero. Each further negative endpoint with derivative changing from negative to positive also gives just one zero. For order zero the minimum is negative since already at $x=3$ the sign is negative, as checked by the same sums. Thus there are two zeros for order zero below $x_+$. Both are below $x_-$ since the sign at $x_-$ is positive.

Consequently the disk count strictly below $\alpha^2$ is $2+2+2=6$ from orders zero, one and two. For the sectors, $j_{3/5,2}>x_+$ excludes every second radial level even in the largest sector. Exactly the angular indices $q=1,\ldots,m$ have first radial frequency at most $\alpha$.

**Why six cannot replace five in (2).** For $0\le t\le1$ remove from $B$ the six parts $t\le r<1$ of the zero rays of $\phi$, including the origin when $t=0$. Call the open set $B_t$. The function $\phi$ is a Dirichlet eigenfunction at $L$ for every $t$, since it vanishes there and is smooth through the rays. Its positive and negative truncations away from zero give the $H^1_0$ assertion. At $t=1$ we have $\lambda_6<L=\lambda_7$. At $t=0$ the six separate sectors have $\lambda_6=L<\lambda_7$.

The ordered eigenvalues vary continuously. For $0<t<1$ use a radial piecewise linear change of radius mapping $0,t,1$ to $0,t',1$. As $t'\to t$ its radial and tangential stretch factors converge uniformly to one. At $t=1$ use compactly supported tests in the disk and monotonicity. At $t=0$ take any fixed number of orthonormal low modes extended by zero to the disk. Subsequences converge strongly in $L^2$ and weakly in $H^1_0$. Their limits have zero trace on each open ray by restriction to compact subsegments, so min–max and monotonicity give convergence to the sector spectrum. Thus somewhere in $0<t<1$ we have $\lambda_6(B_t)=\lambda_7(B_t)=L$. Otherwise the continuous pair would have to pass through $\lambda_6<L<\lambda_7$, impossible since $L$ is always an eigenvalue. The set $B_t$ is connected for $t>0$. These cuts test the spectral lemma only. They are not scattering examples.

**What worked.** The six pieces of one limiting disk mode can be used as separate tests in the changing domains. Every additional ray on which the limiting space has a nonzero trace contributes a negative direction through (7), until the last edge of the cycle. Two remaining zero rays already reduce the available dimension to six.

**What did not suffice.** Containment and eigenvalue counting by themselves yield only $kR\ge\alpha$. Discarding the interaction in (7) would miss the uniform gap. This argument places no restriction on sufficiently large enclosures beyond the stated radius bound.
