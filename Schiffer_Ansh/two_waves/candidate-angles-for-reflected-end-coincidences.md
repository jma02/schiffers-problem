# Candidate directions when the first derivatives coincide

Use the class of [noncircular images of disk arrays](two-waves-for-noncircular-images-of-disk-arrays.md), but **drop all comparisons** between $|v_l|$ and $|v_1|$ in (1) there. Keep just $v_1\ne0$ at every first step. In the notation there, for a reduced list ending in the second plane write
$$
            X_i(S)=u_i+\frac{v_i}{S}+\frac{w_i}{S^2}+O(S^{-3}),
                       \qquad 1\le i\le l .
$$
The starting plane is the first for odd $l$ and the second for even $l$. Use these coefficients before rotating the physical obstacle. Retain the lists of length $l\ge2$ with $|v_l|=|v_1|$. This is a finite test since (2) there gives geometric decay. For any retained list set
$$
     D_0=u_l-u_1,\qquad
     C=\frac{3(w_1-w_l)-\sum_{i=1}^{l-1}(v_i u_{i+1}-v_{i+1}u_i)}{v_1}.   \tag{1}
$$

**Theorem.** Fix $k>0$ and suppose a distinct admissible sound-soft competitor matches both prescribed waves of directions $d_1,d_2\in S^1$, viewed as unit complex numbers. At least one of the following tests must pass.

1. For nonparallel directions some **odd** retained list has
$$
     v_l=v_1,\qquad C=\overline{D_0},\qquad
              k\Re(d_j D_0)\in 2\pi\mathbb Z\quad(j=1,2).                \tag{2}
$$
2. For opposite directions $d,-d$, some **odd** retained list has
$$
             v_l=v_1,\qquad \bar d C+d D_0\in(4\pi/k)\mathbb Z,            \tag{3}
$$
or some **even** retained list satisfies the following test. Form the coefficients with $f$ replaced by $\bar d f$, including the conjugate change in the second plane, and evaluate (1) with these new coefficients, calling the results $C_d,D_{0,d}$. Then
$$
                 d^2v_l=v_1,\qquad
                 C_d+D_{0,d}\in (2\pi/k)(2\mathbb Z+1).                  \tag{4}
$$

In particular, suppose that for each retained odd list with $v_l=v_1$ at least one of $C,D_0$ is nonzero. At any fixed $k>0$ there is an explicit **finite set of directions** outside of which a match at any two distinct directions is impossible. Both directions of a matching pair must belong to that set. For example this conclusion holds if $u_l\ne u_1$ on those lists. No choice of a test direction is made from the far field.

To construct the set, in (2) with $C=\overline{D_0}$ we have $D_0\ne0$ under the additional assumption. There are only finitely many admissible integers since $|\Re(d D_0)|\le |D_0|$, and each real equation gives at most two points of the unit circle. In (3) for each integer $n$ with $4\pi|n|\le k(|C|+|D_0|)$ solve
$$
                       D_0d^2-(4\pi n/k)d+C=0.
$$
It is not the zero polynomial. In (4) take the two square roots first. Include both signs for opposite pairs. This proves finiteness. Without the additional assumption the tests themselves still apply. For example, excluding $C=\overline{D_0}$ on all retained odd lists with $v_l=v_1$ suffices for **every** nonparallel pair at **every** positive frequency.

## 1. Why the same displacement occurs in the two tests

The fixed-end proof of the noncircular image theorem applies up to the exclusion of a graph with one direct and one reflected end. More precisely, if no such graph arising from a point of large positive signed growth is possible, the angular estimates select a fixed pair of lifts and give a contradiction. This implication used only regularity on the closed original exterior, the holomorphic and Hölder assumptions and the estimate (2) there. Thus a distinct match forces such a graph. In the nonparallel case the two slopes must agree, so the list is odd. In the opposite case rotate by $\bar d$ so both coefficients of each plane are equal. In either calculation the sector has
$$
                  T=S+x,\qquad x\to C_* .
$$
Here $C_*$ denotes the displacement on that determination, to be calculated. A list of length one is already excluded by the proofs there using only $v_1\ne0$ for that list.

Write $\alpha,\beta$ for the horizontal and vertical coefficients of a chosen signed incident field, $\alpha\beta=-p=-k^2/4$, and let $b$ be the physical anchor. For nonparallel directions use the signed choices growing on a common subsector. On an odd list the starting variable is horizontal for both. The short-segment calculation (7)–(14) of the [direct and reflected graph proof](one-direct-and-one-reflected-end-for-opposite-waves.md) works with $e^{\alpha s+\beta X_1(s)}$ at the first transfer and $e^{\alpha T+\beta X_l(S)}$ in the last formula. The argument needs just the growing sector for each field and uses the exact $x$ of the graph up to exponentially small errors.

For opposite directions in the rotated coordinates $\alpha=\beta=\pm ik/2$. The same calculation and half-turn comparison give exponentially accurate agreement at common points in (10) of that proof. On the opposite ray the first sign's approximate graph is evaluated by its holomorphic formula on the **whole annulus**. This is why both coefficient comparisons below can use the very same $S,x$, even though the first sign decays on the second ray.

In both cases the constant term and the logarithmic equation are
$$
 \begin{split}
 e^{\alpha C_*+\beta(u_l-u_1)}&=(-1)^{l+1},\\
 \alpha(x-C_*)&=\beta(X_1(S)-u_1-X_l(S)+u_l)\\
    &\quad+\sum_{i=1}^l\left(\log M_i(X_{i+1}(S))-
                           \log M_i(X_{i-1}(S))\right)+O(e^{-c|S|}).       \tag{5}
 \end{split}
$$
Use $X_0=S$, $X_{l+1}=S+x$ and the ratios $M_i$ of Section 3 there. Each logarithm tends to zero. The expansions to second order are
$$
 \begin{split}
 \log M_i(y_0+O(S^{-1}))&=-\beta v_i(y_0-b)S^{-2}+O(S^{-3}),\\
 \log M_i(S+x)&=-\beta v_i S^{-1}
       -(\beta(v_i(x-b)+2w_i)+2\beta v_i/\alpha)S^{-2}+O(S^{-3}).
 \end{split}                                                             \tag{6}
$$
These follow from the same kernel expansion there with $p=-\alpha\beta$. In the nonparallel case the first coefficient of $x-C_*$ is $2(\beta/\alpha)(v_1-v_l)$. Comparing the two distinct ratios gives $v_l=v_1$. At the second order the terms with $2\beta v_i/\alpha$ cancel, so the coefficient is
$$
                \frac{\beta}{\alpha}
                  \left(3(w_1-w_l)-v_1 C_*
                     -\sum_{i=1}^{l-1}(v_i u_{i+1}-v_{i+1}u_i)\right).
$$
The anchor terms cancel in the sum. Thus $C_*=C$. From the first line of (5) we have
$$
                   \bar d_j C+d_j D_0\in(4\pi/k)\mathbb Z .
$$
Vanishing of both imaginary parts implies $D_0=\bar C$, since the two directions are real-linearly independent. This proves (2).

## 2. The third coefficient for opposites

Work now with the rotated coefficients until the last paragraph. Equation (6) in (5), after division by $\alpha=\beta$ and comparison of the two signs, gives $v_l=v_1$ at second order. Use the part of $\log M_i$ even under $\alpha\mapsto-\alpha$. Through order three it is
$$
 \begin{split}
  [\log M_i(y_0+O(S^{-1}))]_{\rm even}
                 &=-2v_i(y_0-b)S^{-3}+O(S^{-4}),\\
  [\log M_i(S+x)]_{\rm even}
                 &=-2v_i S^{-2}-(2v_i(x-b)+6w_i)S^{-3}+O(S^{-4}).
 \end{split}                                                             \tag{7}
$$
Here $x$ is held fixed when taking the two signs. To verify the formulas let $r=1/S$, $d'$ denote backward displacement along the short segment, and suppress the index $i$. In the kernel of (3) of the graph proof substitute $X(S)=u+vr+wr^2+cr^3+O(r^4)$ and $1/(S-d')=r/(1-rd')$. The trace ratio after removal of the exponential is
$$
            1+2\alpha v_1 d' r^2+O((1+|d'|)^2 |r|^3).
$$
Indeed the normalized trace has first coefficient $2\alpha v_1$ by (7) there. To justify the error in the ratio, expand the normalized traces through second order with remainder $O(R^{-3})$ on that quarter. Substitute the known first-order expansion on the last half in the integral equations. Their normalized kernels gain a factor $O(1/R)$, and terms earlier than the half are exponentially small. Expanding the kernels through second order and integrating the exponential moments gives fixed coefficients at the running endpoint. This proves the ratio estimate by subtraction.

In the kernel
$$
 \sum_{n\ge1}\frac{(-p)^n (X(S)-X(S-d'))^{n-1}(y-b)^n}{(n-1)!n!}
                                      X'(S-d')
$$
only $n=1,2,3$ are needed since $X(S)-X(S-d')=O(|d'|/R^2)$. Multiply by the ratio, replace $(d')^j$ by $j!/\alpha^{j+1}$ and take the logarithm of one plus the integral. The even terms are (7). The expansions have remainder $O(R^{-4})$ after integration by the exponential weight, since the pointwise remainder on the last quarter is bounded by $C R^{-4}(1+|d'|)^N$ for a fixed $N$ by the convergent series. [Symbolic checks](check_candidate_angles.py) implement these substitutions including the general second order.

Take the even part in (5). Its left side and first term on the right cancel. Inserting (7) and $v_l=v_1$, the coefficient at order three gives
$$
              0=6(w_1-w_l)-2v_1 C_*
                          -2\sum_{i=1}^{l-1}(v_i u_{i+1}-v_{i+1}u_i).
$$
Thus $C_*$ is exactly (1) in the rotated coordinates.

Return to the unrotated maps. For an odd list the starting plane scales by $\bar d$, and the final plane by $d$. Therefore $v_1,v_l$ are unchanged. The two second coefficients and each summand in (1) scale by $\bar d$, so $C_*=\bar d C$, and the center difference becomes $dD_0$. The first line of (5) gives (3). For an even list both starting and ending planes scale by $d$ but the first step ends in the first plane. Thus the first coefficient stays $v_1$ and the last becomes $d^2v_l$. The constant equation gives exactly (4).

**What worked.** The third coefficient for opposites yields the same displacement test as the second for nonparallel directions. It restricts the phases even when comparison of the first derivatives alone is inconclusive.

**Limitation.** These are necessary conditions. A surviving list does not construct a competitor. In particular when $C=D_0=0$ for an odd list with equal first coefficients, the displayed phase tests impose no direction restriction.
