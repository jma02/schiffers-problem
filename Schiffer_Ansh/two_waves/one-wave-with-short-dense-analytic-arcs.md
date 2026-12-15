# One prescribed wave with short analytic arcs, even when the arcs are dense

Let $\mathcal K$ be a compact family of bounded nonempty planar sound-soft obstacles with $C^2$ boundaries and connected exteriors, in the topology of $C^2$ embeddings used in [the arbitrary-directions proof](arbitrary-directions-and-short-analytic-boundary.md). Let $A(D)$ be the relatively open set of real analytic points of the wall. Write $|A(D)|$ for its arclength summed over all components.

**Theorem 1.** For $0<k_-\le k_+<\infty$ there is a positive $\epsilon$ depending only on $\mathcal K,k_-,k_+$ such that, for any $D\in\mathcal K$ with smooth boundary and $|A(D)|<\epsilon$, any $k\in[k_-,k_+]$ and any **single prescribed** $d\in S^1$,
$$
      u^\infty_D(\hat x,d,k)=u^\infty_{D'}(\hat x,d,k)
                         \quad(\hat x\in S^1)
                  \quad\Longrightarrow\quad D=D'
$$
for every bounded admissible $C^2$ sound-soft competitor $D'$ with connected exterior. Only the true obstacle is required to belong to the family. No uniform control of derivatives above order two is required.

The same statement holds on some $C^2$ neighborhood of each fixed admissible obstacle, with a threshold depending on the neighborhood. This follows by the convergent-sequence argument in the arbitrary-directions proof. The analytic set here can be dense in the entire wall, as in the example of [Section 4 of the nonparallel proof](two-prescribed-waves-and-short-analytic-boundary.md). The one-wave part of the previous theorem used the length of its closure, which can be much larger.

We prove a contact result that allows the stronger condition. For one prescribed wave complexify the real and imaginary parts of its total field to a two-entry column $V$ in $z=x_1+i x_2$, $w=x_1-i x_2$. Write $E$ for the exterior and $E^*=\{\bar z:z\in E\}$. Consider all joint zero curves in the product $E\times E^*$, on all common determinations, excluding isolated joint zeros. Say that $a$ is reached with the other coordinate free if some $(a,b)$ in the closure of this union has $a\in\partial E$ and $b\in E^*$.

Let $\Sigma=\partial E\setminus A(D)$, let $\Sigma'$ be its set of accumulation points, and iterate using $\Sigma''$ and $\Sigma'''$. These are closed sets on the wall. In particular $\Sigma'$ need not be the set of accumulation points of the *contacts*.

**Theorem 2.** For a smooth true wall, no point of $\Sigma'''$ is reached with the other coordinate free. In particular, among nonanalytic wall points at most countably many can be reached with the other coordinate free. This holds also with the coordinates interchanged.

The issue is that there are only two independent real rows. The [proof of convergence for agreeing ratios](convergence-when-all-derivative-ratios-agree.md) used a third row in a singular case. We show that a second accumulation of exceptional points forces an exact formal identity in that case, which permits the use of two rows.

## 1. The two-row calculation at a regular contact

Work on a wall interval with a joint zero graph $w=B_a(z)$ holomorphic on the fluid side and smooth up to the interval. In this proof the subscript $a$ denotes the actual graph, as opposed to its Taylor series. Assume that along the interval
$$
           B_a'\ne0,\qquad V_w(z,B_a(z))\ne0,\qquad
                              V_z(z,\bar z)\ne0 .                  \tag{1}
$$
The last two inequalities concern columns. Use the physical and arriving determinations respectively at the physical and remote pairs.

At a point of the interval put the physical coordinate at zero with horizontal tangent, and denote the remote value by $b$. Let $q_i(z)=V_{i,z}(z,\bar z)$ and $p=k^2/4$. Choose two independent real row combinations $i=1,2$ with distinct physical orders
$$
                        q_i(z)\sim d_i z^{h_i-1},\qquad
                           1=h_1<h_2,\quad d_i\ne0 .
$$
The existence and finiteness of the orders follow from [Section 2 of the matching-orders proof](matching-orders-at-a-wall.md), using both quadratures. Suppose a common Taylor series $U$ with $U(0)\ne0$ gives
$$
                   V_{i,z}(z,B_a(z))=U(z)q_i(z)
                       \quad\text{as formal series},\quad i=1,2.   \tag{2}
$$

**Lemma.** The wall is analytic at this point if either $U(0)\ne1$ or $U\equiv1$ as a formal series.

To prove it, use the [convergence proof](convergence-when-all-derivative-ratios-agree.md) with two rows. Its equations (1)–(9) use only the rows present. To clarify, the three unknown series there are the remote graph $B$, the physical value $S$ of $\bar z$ along the wall and the reflected graph value $B^*(S)$, with $*$ conjugating the coefficients. For the physical and remote fields constructed from these series let $M_i$ be the physical trace and $J_2=q_2 R_1-q_1 R_2$, where $R_i$ is the $w$ derivative of the remote field at the graph. They vanish at the formal solution by (2), the Dirichlet condition and $R_i=-Uq_i/B'$. The linearized equations use the three normalized variations $\delta,\alpha,\chi$ in (8) of that proof. For $U(0)\ne1$, the first case of its Section 3 uses only $M_1,M_2,J_2$ and proves convergence.

Suppose now $U\equiv1$. We explain the modification to Section 3 there. With $k_i(z,u)=q_i(u)/q_i(z)$, the two equations obtained from (9) are
$$
 \begin{aligned}
 \frac{\dot M_2}{q_2}-\frac{\dot M_1}{q_1}
         &=\int_0^z (k_2-k_1)(z,u)
                  \big(A(z,u)\alpha(u)+E_0(z,u)\chi(u)\big)\,du,\\
 \frac{\dot J_2}{q_2 R_1}
         &=\int_0^z (k_2-k_1)(z,u)
                  \big(L(z,u)\alpha(u)+H(z,u)\chi(u)\big)\,du .
 \end{aligned}                                                     \tag{3}
$$
Here $E_0$ denotes the kernel called $E$ there. The term $(q_2'/q_2-q_1'/q_1)(1-1/U)\alpha$ is zero **at every degree**. This is why merely knowing $U(0)=1$ would not suffice for (3).

Divide both equations by $z$ and substitute $u=zv$. At $z=0$ the weight is $v^{h_2-1}-v^{h_1-1}$ in both. Apply
$$
               \frac{(D_z+h_2)(D_z+h_1)}{h_1-h_2},
                              \qquad D_z=z\,d/dz .
$$
Indeed the moment of the weight against $v^j$ is $(h_1-h_2)/((j+h_1)(j+h_2))$. The terms acting on the coefficients of $\alpha,\chi$ of the same degree therefore have matrix
$$
                \begin{pmatrix}
                       p b & -p\bar b\\
                       p^2 b^2/2 & p
                \end{pmatrix}.                                    \tag{4}
$$
For the second row, (7) and (9) of the convergence proof give $L(0,0)=pB'(0)+p^2 b^2/2-pB'(0)/U(0)$ and $H(0,0)=p$. The determinant is $p^2 b(1+p|b|^2/2)\ne0$ since the second coordinate is free. The normalized equation of $M_1$ has local term $-\delta+\alpha-\chi$ and gives the remaining row.

For completeness, the estimates needed to use this matrix in the convergence argument also hold with the changed second equation. Each positive-degree kernel coefficient after $u=zv$ vanishes at $v=1$ because $k_2(z,z)=k_1(z,z)=1$. If its first derivative in $v$ is bounded by $c_l$ at degree $l$, its action taking input degree $j$ to degree $j+l$ after the indicated Euler polynomial costs at most
$$
        C(1+j+l)^2 c_l \int_0^1 v^j(1-v)\,dv
                       \le C'(1+l)^2 c_l .
$$
This is exactly (13) there with two derivatives for both equations. All operations on the residuals cost only fixed degree shifts and a factor at most $C(1+m)^2$ when truncated at degree $m$. Thus the entire argument of Section 4 there applies, in particular its estimate (16) on successive groups of coefficients. It uses the linearization at the formal solution, where (3) holds, so no assumption about $U$ at polynomial trial values is needed. The Taylor series of the wall, graph and fields converge.

Finally [Sections 1–3 of the flat-error proof](excluding-agreement-to-every-order.md) use only two real rows with distinct orders, a common series as in (2) and these convergent reference fields. They apply without change. Specifically the normalized errors differ by an integral whose kernel vanishes at the moving endpoint. Two derivatives recover the leading term $\Re(pbG)$ in (13) there, where $G$ is the holomorphic flat graph error times a common meromorphic factor. The weighted diameter inequality forces that error and the physical wall error to vanish. The wall is analytic, proving the lemma.

## 2. Two successive accumulations on the interval

At every nonanalytic point of the interval satisfying (1), the two columns
$$
                     V_z(z,\bar z),\qquad V_z(z,B_a(z))            \tag{5}
$$
are proportional. Indeed the leading power of the graph displacement at that point is one since $B_a'\ne0$. The smallest physical and remote orders are both one by (1). The [matching-orders theorem](matching-orders-at-a-wall.md), valid for one prescribed wave, forces $h_i-m_i$ independent of the row. It is zero, by taking a row avoiding both lowest-order kernels. Consequently the linear functionals on row coefficients given by $V_z(z,\bar z)$ and $V_w(z,B_a(z))$ have the same kernel. Use $V_z(z,B_a(z))=-B_a'(z)V_w(z,B_a(z))$ for (5).

Shrink the interval locally so one scalar row of the first column never vanishes. Define $U_a$ on the interval to be the quotient of that row of the second column by the corresponding row of the first. This is a smooth complex function. At every point of $\Sigma$ on this interval,
$$
                    V_z(z,B_a(z))-U_a(z)V_z(z,\bar z)=0,
                                      \qquad U_a(z)\ne0.           \tag{6}
$$
The first and second coordinates transform by conjugate rigid motions under a change of tangent coordinates, so the quotient of the two $z$ derivatives is unchanged.

If $z_*\in\Sigma'$ on the interval, the vector difference in (6) vanishes to every Taylor order at $z_*$. Otherwise a first nonzero Taylor coefficient of some entry in a regular real parameter would preclude accumulating zeros. The same holds in powers of the wall coordinate $z-z_*$ by invertibility of the parameter to first order. Thus (2) holds there with $U$ the series of $U_a$. Since $\Sigma$ is closed the point is nonanalytic. The first case of the lemma forces
$$
                           U_a=1\quad\text{on }\Sigma'
                                    \text{ in the interval}.      \tag{7}
$$
At a point of $\Sigma''$ the same Taylor argument applied to (7) gives $U\equiv1$. This contradicts the second case of the lemma. Hence the interval contains no point of $\Sigma''$.

## 3. Contacts with no rank assumption

We prove Theorem 2. Consider any contact at $(a,b)$, $a$ on the smooth wall and $b$ free. Use [Section 4 of the tangency proof](tangency-at-the-wall.md) to select an actual determination with joint germs accumulating at this pair. That argument uses the finite projection over a compact free coordinate, and does not require two waves. Translate $a$ to zero, with horizontal tangent. By the splitting in [Section 1 of the two-branch proof](two-branches-at-a-multiple-wall-contact.md), one such joint graph has the one-sided expansion
$$
              B_a(z)=b+t(z),\qquad t(z)\sim\lambda z^\beta,
                             \quad\lambda\ne0,\quad\beta>0 .
$$
The splitting and leading terms in that section precede any assumption on the number of occupied graphs. In particular the chosen graph exists over a full small fluid patch.

We justify that (1) holds along the two punctured sides, even if it fails at the original point. Take a nontrivial real row $V_i$, with $V_i(0,b+v)\sim c_i v^{m_i}$, $c_i\ne0$. Section 1 of the [smooth wall proof](one-branch-at-a-smooth-wall.md) through its (5) uses just this graph and the mixed equation. It gives
$$
            V_i(z,b)\sim -c_i\lambda^{m_i} z^{j_i},
                      \qquad j_i=\beta m_i\in\{1,2,\ldots\}.
$$
That axis function is smooth up to the wall. On the scale $|v|\le C|z|^\beta$, the field is $O(|z|^{j_i})$, with the analogous bound on paths in the first coordinate of length $O(|z|)$ from zero, by double integration from the two axes. Hence
$$
 \begin{aligned}
         V_{i,w}(z,b+t(z))
              &\sim m_i c_i\lambda^{m_i-1}z^{j_i-\beta},\\
         V_{i,z}(z,b+t(z))
              &\sim -j_i c_i\lambda^{m_i} z^{j_i-1}.
 \end{aligned}                                                     \tag{8}
$$
Indeed the difference of the first derivative from the $w$ derivative at $(0,b+t(z))$ is $O(|z|^{j_i+1})$ by the mixed equation. For the second line integrate from $(z,b)$ at cost $O(|z|^{j_i+\beta})$ and use the differentiated Taylor expansion there.

The estimates hold uniformly up to the edge. To see the edge root explicitly, scale $v=z^\beta u$ and divide by $z^{j_i}$. The limiting polynomial is $c_i(u^{m_i}-\lambda^{m_i})$ with a simple root at $\lambda$. On a small circle around that root the contour root formula gives the same graph continuously to the punctured edge, smooth there by the smooth one-sided field data and nonzero scalar derivative. Equations (8) therefore also give $B_a'(z)\sim\beta\lambda z^{\beta-1}$. The physical derivative of this row has nonzero finite leading term $d_i z^{h_i-1}$ along the edge by [the physical order calculation](matching-orders-at-a-wall.md). Thus (1) holds locally at every nearby wall point except possibly the center.

Section 2 now excludes all points of $\Sigma''$ in a punctured wall neighborhood of $a$. Hence $a\notin\Sigma'''$. The set $\Sigma\setminus\Sigma'''$ is countable because it is the union of the isolated points of $\Sigma,\Sigma',\Sigma''$, each countable by a countable basis for the wall. Conjugation and interchange give the other coordinate assertion. This proves Theorem 2.

## 4. Application to the inverse problem

Use the proof of [short analytic boundary for arbitrary directions](arbitrary-directions-and-short-analytic-boundary.md) with a single prescribed wave throughout. The only use of a second wave there was to exclude all but countably many nonanalytic wall endpoints with the other coordinate free. Theorem 2 now does this for one wave. In particular the projected wall endpoint measure on the covering disk is dominated by exterior harmonic measure from a compact fluid set, so the exceptional points have zero measure. The remaining endpoints with only one coordinate reaching the wall have measure at most $C|A(D)|$ by the uniform harmonic measure density bound there.

Thus (4)–(5) of that proof hold along the putative counterexample sequence with $l_n=|A(D_n)|\to0$ and one wave. Its limiting positive-area argument uses only that first wave and the bound on $l_n$, including when the competitor is contained in the true obstacle. It gives the same contradiction, proving Theorem 1.

**What changed and what remains.** Agreement of the derivative ratios at one point with value one does not remove the local term of the linearization. Accumulation in (7) gives the stronger identity of Taylor series that does. The [checks](check_one_wave_accumulation.py) verify the two-row coefficient calculation. This proof only bounds the exceptional set by a countable set, which is sufficient for harmonic measure. It requires smoothness to take Taylor expansions at accumulation points and gives no numerical threshold. In particular it does not settle arbitrary walls for two prescribed waves.
