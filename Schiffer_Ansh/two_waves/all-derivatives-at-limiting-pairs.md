# All derivatives of the zero conditions at a limiting pair

In the planar sound-soft problem let $D$ be a fixed bounded obstacle with $C^2$ boundary and connected exterior, and fix $k>0$. Suppose distinct pairs of distinct directions converge, and for each pair one admissible competitor different from $D$ matches both complete complex patterns. The competitors may vary. Take the fixed changed component, subsequence and strip of the [finite-limit theorem](finitely-many-limiting-directions.md). Use the four real rows of the limiting pair as in the [first derivative test](four-real-equations-at-a-limiting-pair.md), including the angular derivative in case of coalescence. Opposite incidences are allowed.

At a good finite stop write the state as $X=(z,w,P)$ and put
$$
\begin{aligned}
 p&=k^2/4,\qquad J(X_1,X_2)=\sum_{n\ge0}(-pX_1X_2)^n/(n!)^2,\\
 R&=\Re P(z,\bar z),\quad C=(P_x+\overline{P_y})(z,\bar z),
       \quad \mu=A'(w)-P_y(z_0,w),\\
 M(\xi,\eta)&=\Re(C\xi+\mu\eta).
\end{aligned}                                                        \tag{1}
$$
Here $A$ is the anchored edge at $z_0$ and $P(x,y)$ the column of holomorphic histories from [Section 1 of the common null vector proof](terminal-null-vector.md). Along the actual graph
$$
          dP(x,y)=\mu J(x-z,y-w)\,dw,\qquad dR=M(dz,dw).             \tag{2}
$$
We write $J_{z,w}$ for the displayed kernel as a function of the two trial variables. At the stop $R=0$ and the real rank of $M$ is at most two.

Suppose the two columns $\Re\mu,\Im\mu$ are independent. Select two rows on which they are independent, called the pivot rows. Near the state define the real linear map $T$ by
$$
       \Re(C\xi+\mu T\xi)_{\rm pivot}=0 \quad(\xi\in\mathbb C).
$$
Define two real analytic vector fields on states by
$$
       H_\xi=(\xi,T\xi,\mu J_{z,w} T\xi),\qquad \xi=1,i.            \tag{3}
$$
All derivatives of functions along these fields include the history variable. These vector fields describe potential motions that keep the pivot values zero. **The actual holomorphic continuation in the fluid is not assumed to follow them.**

**Theorem.** Apart from a set of strip labels of length zero, at every such good finite stop
$$
              H_{\xi_1}\cdots H_{\xi_m}R=0
        \quad (m\ge0,\ \xi_j\in\{1,i\}).                           \tag{4}
$$
The order of the operators matters. The identities include all orders and all orderings. In particular the two quadratic forms in [the earlier test](terminal-null-vector.md) vanish identically. Indeed differentiate $M(\xi,T\xi)=0$ in the other lifted direction and project modulo $\operatorname{im}M$. The derivative of $T$ drops out and (2) gives exactly the bilinear form there.

We prove (4) also at all contacts reached by sufficiently short physical paths near such a stop. We include the details since these contacts need not be regular boundary points of the limiting material.

## 1. Local continuations and a rectangle estimate

Use $b$ for the original stop, $\Omega$ for the limiting fluid accessible from the changed rim and $L$ for the limiting closed material inside it. Continue the inverse graph $w=W(z)$ along rectifiable paths in $\Omega$ starting at late marks of the arriving path. Use the flow of (2) with $z$ held fixed,
$$
 P=\Phi(z,w,Q),\qquad \Phi(z,w_b,Q)=Q,\qquad
 dQ=G(z,w,Q)\,dz,\quad G=-(\Phi_Q)^{-1}\Phi_z .                    \tag{5}
$$
Then $G=O(|w-w_b|)$. All analytic estimates are local in the state. Histories can be taken in the sup norm on a large closed bidisk with all evaluations in its interior. The formulas apply separately to the whole angle family, locally uniformly on complex angle compact sets.

We recall the following facts from [Sections 2 and 3 of the common null vector proof](terminal-null-vector.md). Only the argument **before** the exclusion of contacts by quadratic forms is needed.

* For sufficiently late starts, short physical length and $|w-w_b|$ small, continuation is possible until one of these bounds intervenes or $L$ is hit. Contact includes an endpoint of a finite length path. No bound on winding is used. The physical fields $-2R$ and their counterparts for all angles are single valued on the reached open set, by angular analyticity and agreement with late actual rivals. We allow different determinations of $W$ and $P$.
* On approach to $L$ by such a path there is at least a sequence tending to the end on which $R\to0$. Indeed, a rival missing the closed path would give a local finite complex parametrization of the terminal graph, which is impossible by the angular trace argument. First contacts with late rivals tend to the end. At preterminal contacts take the two matching zero identities, using divided differences when needed, and pass to the limit. In the case of infinitely many contacts only at the end, the fixed one-sided fiber argument gives a limit of $w$ and infinitely many angular zeros there, impossible. All uses of nonvanishing at some incidence persist here by (5) and the original good stop.
* An analytic extension of the four rows $R$ across a reached contact, agreeing in a fluid neighborhood on the arriving side, is impossible. For clarity, the extension need only be known on an open disk about the contact agreeing on a final part of the access with its germs. In fact, for $U=2R$ one has
$$
                 U_z=C+\mu W'.                                    \tag{6}
$$
  Use one row with nonzero $\mu$ to prescribe $W'$ in (6) and use (2) for the history. Along straight real paths this is a real analytic ordinary differential equation with uniform existence radius at late marks, since $U$ extends and all the states stay near $b$. Equivalently integrate along radial segments from a late mark, with their endpoints as two real parameters. Solutions depend real analytically on the parameters, coincide locally with the original $W,P$ by uniqueness and are holomorphic throughout the resulting disk by the real analytic identity theorem. The disk can be chosen to include the terminal tail. Equation (2) now extends the entire angular family, with a nonzero value for some angle near the contact. This contradicts the angular trace argument of [Section 3](terminal-null-vector.md) using wall arcs of infinitely many late rivals. In applying this observation to an open side abutting a contact, one may take a short straight final access in that side.

Normalize the two pivot entries of $R$ by a fixed invertible real matrix to give a complex physical field $Y$ such that at $b$ the real linear map $\eta\mapsto\Re(\mu_b\eta)_{\rm pivot}$ becomes the identity. A rotation in the range is also allowed. Near $b$, for $|w-w_b|\le 5\delta$, sufficiently late starting marks and added length tending to zero,
$$
       Y=w-w_b+O(\delta^2)+o(1),\qquad
       |Y_{\bar z}|\le C\delta |Y_z|+C,\qquad \Delta Y=-k^2Y .       \tag{7}
$$
For the derivative estimate take the starts late enough and lengths small enough at fixed $\delta$. This follows by differentiating (2) as in (12) of the earlier proof. In a rotated normalization the leading term is rotated as well. Also, for sufficiently close states in this neighborhood,
$$
    |\Delta w|\le C\bigl(|\Delta Y|+|\Delta z|+\|\Delta Q\|\bigr).    \tag{8}
$$
Here and below $\Delta$ on a variable in a comparison of states denotes a difference. This is the inverse function theorem in the two real coordinates of $w$ at fixed $z,Q$.

We use a consequence of (7). Consider complex coordinates $y$ obtained from $Y$ by a fixed affine similarity. Consider a closed rectangle in $y$ given by
$$
               -a\le\Re y\le1,\qquad |\Im y|\le a,\qquad 0<a<1/4 .
$$
Assume its inverse image in the **value plane** of $Y$ avoids zero, and throughout the rectangle the $w$ cutoff cannot intervene. Take seeds tending to $y=0$ and a path of length at most $s\to0$ from each seed reaching the edge of a fixed small disk about $y=0$ inside the rectangle. Suppose the estimates hold with $C\delta$ small depending on $a$, with room for added paths of length $AJs$ staying in the rectangle, for any fixed large $A,J$. Then for all sufficiently small $s$ a path from the seed can reach the right side inside the rectangle with length at most $AJs$, for fixed sufficiently large $A,J$.

Here are details of the energy estimate. Work in the physical disk of radius $Js$ centered at the seed with the indicated length bound, also requiring $y$ to stay in the open rectangle. Suppose the right side cannot be reached. In $y=X+iV$ use
$$
 f=e^{\alpha X}\cos(\alpha V)-(1+e^{-\alpha a})/2
          +\epsilon(X^2+V^2),\qquad \alpha=\pi/(2a)
$$
with small fixed $\epsilon>0$. It is positive near zero and strictly negative on the other three sides. As in (13) of the earlier proof,
$\Delta_z f\ge c|\nabla y|^2-C'$ where the last constant may depend on the fixed similarity. Use the radial logarithmic cutoff one inside $\sqrt J s$, zero before $Js$, and the cutoff in infimum admissible length one up to $AJs/3$, zero from $AJs/2$ onwards. Test with their squared product times the positive part of $f-\varepsilon$ for small $\varepsilon>0$. This is compactly supported by the compact path argument following (14) there. Indeed a limiting lifted path cannot hit $L$, since the closed rectangle avoids $Y=0$ and contacts have a subsequence with that value in the limit. At the remaining sides $f<0$, and a limiting right-side point with $f>0$ could be reached by a short final segment from a late approximating path. No inner radial cutoff is needed. Thus on the plateau with $|y|\le2\beta$ for a small fixed $\beta>0$ we get
$$
      \int |\nabla y|^2\le C_a((\log J)^{-1}+A^{-2})+C'J^2s^2.     \tag{9}
$$
Choose $\beta$ smaller if necessary so the given short path crosses from $|y|<\beta/8$ to $|y|=\beta$. This contradicts (9). In detail, [Section 5 of the same proof](terminal-null-vector.md) applies along this part of the path in place of a circular arc. In the metric with squared factor $(10t/s)^2+|\nabla y|^2$ take disjoint balls of radius $t$ about points separated by $3t$ in $|y|$ between $\beta/4$ and $3\beta/4$. There are at least $\beta/(10t)$ balls for small $t$. They lie inside the plateau and the core of the rectangle, with compact closure by the same path argument. Each has metric area at least $ct^2$ by the signed Jacobian and coarea estimate (15) there. The constant term of the metric contributes $O(t^2)$ in the disk of radius $2s$. Choose $t$ small, then $J,A$ large and then $s$ small to get the contradiction. This proof uses the single-valued physical coordinate $Y$, counting each point of the physical disk once.

## 2. Uniform control on short physical paths

We first claim that for almost every stop in the theorem, the supremum of $|w-w_b|$ tends to zero over paths from marks tending to $b$ with added physical lengths tending to zero. Only paths in $\Omega$ are considered. Use the first exit from a small fixed $w$ disk if necessary.

Suppose this fails. There are arbitrarily late marks and arbitrarily short added paths reaching some fixed small distance in $w$. Take any sufficiently small $\delta>0$ below that distance. Rotate the normalization so that one selected pivot entry $u$ is a positive constant $c$ times $\Re Y$. Stop the paths when $|Y|=\delta/100$, possible before $|w-w_b|=\delta$ by (7). Pass to a sequence on which $Y/\delta$ there converges to $v$, $|v|=1/100$. Use these points as seeds. For each desired sign choose $q$ of real part $\pm 4/5$ and imaginary part $1/5$ or $-1/5$ so the segment $[v,q]$ misses zero. The larger of the two distances to zero has a positive uniform lower bound by compactness, since the two possible target vectors are not collinear. Thus we can use a uniform small $a$ for the rectangle in
$$
                    y=\frac{Y/\delta-v}{q-v}.
$$
It avoids $Y=0$, stays in $|Y|<2\delta$ and on its right side $\pm\Re Y> 3\delta/4$, while throughout it $\pm\Re Y>-\delta/16$. The cutoff $5\delta$ in (7) cannot be reached. The reverse of the path just used exits a fixed small core about $y=0$, since its value at the original mark has $Y\to0$. Apply Section 1 with $s$ the short added length. The resulting tracks reach $\pm u>H$ while keeping $\pm u>-H/4$, with $H=c\delta/2$, in arbitrarily small physical neighborhoods of the end. This holds for every sufficiently small $H$.

By [the planar separation argument, Section 6](terminal-null-vector.md), the set of such labels has length zero. Indeed first fix the row $u$ among the four choices and then a common level on a subset of positive outer length if there is one. Choose a common starting disk on the final small-value tails and finitely many distinct endpoints. Use the tracks alternately with the two signs in their cyclic order after last exit from the disk. The sign inequalities pass to a single late actual rival. Each selected row, including a divided difference, is a real Helmholtz solution with zero trace on the changed rim and on the actual material, so the uniform bound on high components used in that argument holds unchanged. Disjoint connections between alternating boundary points give the contradiction. This proves the claim.

Fix a remaining stop, a sufficiently late mark $p_0$ and a sufficiently small $r>0$. Continue along **all** fluid paths from $p_0$ of length less than $r$. We can arrange that the remaining original tail has length $<r/4$, and all these lifts are in an arbitrarily small neighborhood of the original state, by the claim and (5). We call the positive difference between $r$ and the path length its slack. Denote by $d$ the infimum of fluid path lengths from $p_0$.

We need uniform continuity along short added paths with fixed positive slack. More precisely on any sequence of such added paths of length tending to zero the oscillation of $Y$ tends to zero. Suppose otherwise. Take a subsequence with distinct limiting values at the two ends, taking subpaths as necessary. At least one limit $v_1$ is nonzero. Start at that end and apply the rectangle estimate in the coordinate
$$
                       y=(Y-v_1)/(3v_1).
$$
Use, for instance, $a=1/10$. The rectangle avoids zero in the $Y$ plane and its right side requires $|Y|\ge4|v_1|$. To ensure an unreachable side even for very small $v_1$, iterate as follows. Let $B$ be a fixed upper bound for $|Y|$ in the controlled neighborhood. Whenever $4|v_1|\le B$, the rectangle estimate supplies short extensions with new limits of modulus at least $4|v_1|$, after taking subsequences. The old seed supplies the distinct second limit for the next application. After finitely many steps a last application would exceed $B$. At each step the original positive slack is reduced by a length tending to zero, so all the lifts remain controlled. The width $a$ is unchanged and the additive constants in the estimates may depend on the step. This proves the uniform continuity. By (5) and (8) it holds for the whole lifted state along these paths as well.

In particular every reached contact with positive slack has a limit with $R=0$. Also $Y\to0$ uniformly as the Euclidean distance to $L$ tends to zero with fixed slack. Just append the segment to a nearest material point and use the preceding uniform continuity and the subsequence property. We will use holomorphic continuation for $W,P$ and the physical Helmholtz equation for $Y$.

## 3. Differentiating a condition known at all contacts

Let $F$ be a real analytic scalar function of the state near the stop, vanishing at **all** contacts of the preceding neighborhood with positive slack. We prove that $H_1 F$ and $H_i F$ vanish at all of them as well. This will give (4) by induction, starting with each row of $R$.

Suppose one of these derivatives is nonzero at a reached contact $e$. Translate and rotate the physical coordinates so that $e$ is at the origin and the linear functional $\xi\mapsto H_\xi F(e)$ is a nonzero multiple of the vertical coordinate. Here $H_\xi$ is extended real linearly from (3). Work with short paths added near the end of the access to $e$, with fixed slack. By Section 2 all their states can be kept as close to the state at $e$ as desired. For any two contacts joined by a connector of length $l$ in this neighborhood, with the lifts given by continuation along the connector,
$$
             |\Delta z_{\rm vertical}|\le \varepsilon l             \tag{10}
$$
with any prescribed small $\varepsilon$, by shrinking the neighborhood. We allow endpoints by limits. In particular we can use two accesses from a common interior point and compare their ends by reversing the first and following the second. To see (10), (5) gives $\Delta Q=G(e)\Delta z+o(l)$, and (8) gives $|\Delta w|=O(l)$ since $Y$ vanishes at both ends. Transform back by (5) to obtain $\Delta P=\mu_e J_{z_e,w_e}\Delta w+o(l)$. Thus the pivot zero identities give $\Delta w=T_e\Delta z+o(l)$. The difference of the two zero values of $F$ is $H_{\Delta z}F(e)+o(l)$. The error bounds here mean a constant tending to zero with the size of the state neighborhood times $l$.

We give the local geometry in detail. Take $\varepsilon<10^{-3}$. Choose a small square $[-h,h]^2$ centered at the contact, and a point on the access with remaining length $<h/100$. Allow added paths of length $100h$ there, choosing $h$ sufficiently small to have all the preceding estimates. At least one vertical direction from that point reaches the top or bottom without contact, since two first contacts would contradict (10) on the segment between them. Call that side the top. The whole top edge is reached by horizontal motion, since a first contact there could be compared with the original contact by a connector of length $<4h$. The same comparison shows that on any column from the top, its first contact, if present, has height of absolute value $<h/10$.

The set $E$ of columns with a contact is closed in $[-h,h]$ by compactness of the material in the square. The first heights $g(x)$ on $E$ are Lipschitz with constant one. Indeed if one is higher by more than the horizontal separation, start just above the lower one and connect to the higher one by a straight segment. Up to the first hit this is in the reached fluid. The vertical increment along the segment is greater than half its length if the starting point is close enough to the lower contact. Including the initial very short vertical piece from that contact, (10) is violated at this first hit. The two ends here are accessed from the same starting point just above the lower one.

If $E$ contains an interval, the entire upper side of the graph over a smaller interval is in the reached fluid. In a sufficiently small such patch $W,P$ have single-valued determinations by continuation from the top. This follows also by using vertical paths from the top and their nearby translates, which give consistent germs by continuation. The lifts have continuous boundary values by Section 2, using short connectors just above a Lipschitz graph. The same connectors and (8) give Lipschitz boundary values for the state, since both endpoint values of $Y$ vanish. At almost every point of differentiability the comparison leading to (10), now based at that point with connector length bounded by a constant times the horizontal difference, gives
$$
      X'(x)=H_{\xi(x)}(X(x)),\qquad
      \xi(x)=\tau+g'(x)n,\qquad H_{\xi(x)}F(X(x))=0 ,
$$
where $\tau,n$ are the horizontal and vertical unit complex vectors. The last condition solves for $g'=-H_\tau F/H_n F$ analytically near the reference state. Thus the Lipschitz boundary lift solves an analytic ordinary differential equation, first almost everywhere and hence in integral form. By uniqueness it is analytic. Its $z$ coordinate has nonzero derivative, so $W$ extends holomorphically through an interval. Indeed invert the complexified analytic parametrization and subtract the resulting function from the original $W$ on the upper side. The difference is zero on the boundary and extends by zero, by Morera's theorem in straightened coordinates. The history extends by (2), contradicting Section 1.

## 4. When the projection contains no interval

Now the empty columns are dense. Every material point in the square with horizontal coordinate in $(-h,h)$ is on the graph of $g$. Indeed for two material points at different heights in one column, approach that column by empty ones. At the two specified heights move horizontally from an empty column toward the material points until first contact. The two very short horizontal pieces and the vertical interval between them in the empty column would violate (10). Thus, in a smaller square, the material is a subset of a Lipschitz graph with dense gaps. Every fluid point there has short access from the top, using also an empty column and the bottom edge when necessary. All accesses and short loops below stay within the length allowance. There is a single physical family throughout the complement of the material, even though holomorphic lifts around loops might change.

Here is the needed estimate on a closed rectifiable loop in this fluid of length $l$ tending to zero. Continue one lift along it. The oscillation of the state on the loop tends uniformly to zero by Section 2. Thus
$$
          \Delta Q=\oint (G-G_{\rm start})\,dz=o(l).
$$
The pivot field returns to its initial value, so by (8) the changes of $w$ and $P$ are $o(l)$ too. For each real row $U=2R$, write $S=P(z,\bar z)$ for the complex evaluation in that row. By (2) and (6)
$$
                U_z\,dz=dS-P_y\,d\bar z+\overline{P_y}\,dz.         \tag{11}
$$
All evaluations on the right follow the lift. For a fixed smooth test function $\psi$, integration of (11) gives
$$
                 \oint \psi U_z\,dz=o(l).
$$
For the first term integrate by parts after subtracting the initial $S$, using its small net change and its uniformly small oscillation. In the other terms subtract the initial coefficients of $dz,d\bar z$. Thus the integral of $\psi\partial_\nu U$ on a positively oriented simple polygon is $o(l)$, by taking twice the imaginary part. Also $\oint U\partial_\nu\psi\,ds=o(l)$ by the same oscillation bound after subtracting the initial value and using the area bound $O(l^2)$.

Cover the portion of the graph near the support of a test function inside the smaller square by thin boxes. More explicitly partition the horizontal interval by empty columns of mesh tending to zero, including fixed empty outer columns beyond the support. In each subinterval of width $a$ containing material use a rectangle of height $4a$ centered vertically at one of the graph heights there. Its horizontal edges miss the graph by the Lipschitz bound. Its vertical edges are in the gaps. Work away from the outer edges of the original square so that all the boxes lie in the controlled region. The boxes have disjoint interiors, bounded total perimeter and total area tending to zero. Green's second identity off the boxes and the preceding uniform loop estimate give
$$
                     \int U(\Delta+k^2)\psi=0
$$
for each row. The values on the graph have no effect on the integral. Constant coefficient elliptic regularity gives a real analytic solution across the whole smaller square, agreeing in its fluid by continuity. This contradicts (6) and the continuation argument of Section 1. This proves the differentiation assertion and the theorem.

**What worked.** The pivot rows are actual physical solutions. Their simultaneous zero at contacts lets us move a nonzero value in a rectangle avoiding all contacts. Once short paths are controlled, a nonzero derivative of any contact identity forces a local graph. On intervals that graph solves an analytic equation, and on the remaining closed set the loop integrals give continuation without assuming single-valued auxiliary coordinates.

**Where this stops.** The proof requires two independent real columns in the $w$ derivative. It produces all the identities (4), but without a further argument they could hold at a state. Only an accumulating family for one fixed obstacle has been tested.

[Finite checks](check_lifted_derivatives.py) test the signed rectangles, the projection estimate and the flux identity with complex derivatives. They do not test the existence of a scattering pair.
