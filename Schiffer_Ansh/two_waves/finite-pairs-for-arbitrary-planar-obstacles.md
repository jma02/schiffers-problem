# Finitely many failing pairs for an arbitrary fixed planar obstacle

Let $D\subset\mathbb R^2$ be a fixed bounded nonempty sound-soft obstacle with $C^2$ boundary and connected exterior, and let $k>0$. Use closed solids. Write $u_D^\infty(\hat x,d)$ for the full complex far-field pattern with incident wave $e^{ikx\cdot d}$.

**Theorem.** The set
$$
 \begin{split}
 \mathcal B(D,k)=\{(d_1,d_2)\in S^1\times S^1:\ &d_1\ne d_2,\
       \exists K\ne D\ \text{admissible such that}\\
      & u_K^\infty(\hat x,d_j)=u_D^\infty(\hat x,d_j)
                 \quad(\hat x\in S^1,\ j=1,2)\}
 \end{split}                                                       \tag{1}
$$
is finite. The competing obstacles have the same boundary and connected exterior assumptions. Neither solid has to be connected. There is no common bound on the competitors.

**Corollary.** For each $D,k$ there is $\epsilon(D,k)>0$ such that any two distinct directions with $|d_1-d_2|<\epsilon(D,k)$ identify $D$. The same bound works for all first directions. Apart from finitely many relative rotations, **every** pair with a given relative rotation identifies $D$. There are only finitely many different competitors matching any two distinct directions for this $D,k$.

The first two assertions follow by taking the minimum positive separation in the finite list, with any bound greater than two if it is empty, and taking the finitely many relative rotations. The last follows by the [finite list theorem for one pattern](../scratchpad/finitely-many.md). The quantifier on $D$ is essential to the formulation. The argument leaves open the size of the separation bound over varying obstacles and the possibility of an isolated failure in (1).

This extends the [connected obstacle result](finite-pairs-for-connected-obstacles.md). The main difference is that a straight line of possible stops can now be completely surrounded by other components. We will work locally near the limiting material, instead of going out to infinity on that line.

## 1. Setup and the continuation facts used

Suppose (1) is infinite. Make the reductions in [Sections 1 and 4 of the finite-limit theorem](finitely-many-limiting-directions.md). We obtain a convergent sequence of distinct pairs with both coordinate sequences individually distinct, and contained rivals changing a fixed component and restored on the others. The rim of the changed component is real analytic. Pass to the limiting material $L$ inside it in Hausdorff distance and take the open fluid $\Omega$ accessible from the rim. Use the strip in Section 2 there. A positive length set of path labels has good finite stops. Each has an arriving physical path of finite length ending on $L$ and a corresponding free-coordinate path ending strictly in the conjugated true exterior.

We use the following previous arguments. For reference we specify which parts are needed.

* [The common null vector proof](terminal-null-vector.md), Sections 1–3 and 6, gives local inverse continuation, single-valued physical fields, a nonzero value at some angle, contacts with the late rivals, and the sign argument by planar separation. These precede or are independent of the assumption about quadratic forms there.
* [The common harmonic arc proof](common-harmonic-arc-at-limiting-pairs.md), called the arc proof below, gives a local rectangle argument in Section 1, a continuation contradiction even at vanishing derivatives in Section 2, and the local exclusion with two independent equations at contacts in Sections 3–4.
* [The straight segment proof](straight-zero-segment-at-limiting-pairs.md), Sections 2–3, gives the variation of the frozen column on a common arc. [The reflection proof](finite-reflection-lines-at-limiting-pairs.md) confines the resulting line pairs in a fixed free chart.
* [The energy estimate at a zero edge](energy-at-a-free-zero-edge.md) treats a local region in which only one field is required to vanish at contacts. Its two directions of forbidden segments will follow from the variation on a common arc.

The four real rows are the real and imaginary parts of the limiting total fields, replacing the second pair of rows by the angular derivative of the first field in case of coalescence. The approximations in this case use divided differences. Opposite limiting directions are allowed.

Write $z=x_1+ix_2$ for the physical coordinate, $w$ for the free characteristic and $P(x,y)$ for the column of histories at a moving mark with trial variables $x,y$. We recall the equations, with $p=k^2/4$:
$$
 \begin{aligned}
 J_{z,w}(x,y)&=\sum_{m\ge0}
                 \frac{(-p(x-z)(y-w))^m}{(m!)^2},\\
 R&=\Re P(z,\bar z),\quad C=(P_x+\overline{P_y})(z,\bar z),
                            \quad\mu=A'(w)-P_y(z_0,w),\\
 dP&=\mu J_{z,w}\,dw,\qquad dR=\Re(C\,dz+\mu\,dw).
 \end{aligned}                                                       \tag{2}
$$
Here $A$ denotes the anchored edge of the total fields at $z_0$. Their physical continuations are $-2R$. We may use extra rows from the whole angular family in the same formulas. These are continuations of fields of the fixed obstacle, with no additional measurements in (1).

Near a good stop $b$ we can follow $w=W(z)$ by short rectifiable physical paths in $\Omega$ from marks on the arriving tail, while the state stays in its chart. The inverse $W$ is locally holomorphic; zeros of $W'$ are allowed. The physical values are single valued throughout this reached set, by equality for infinitely many actual first angles and analytic dependence on angle. We do not require single-valued histories. With fixed free base $w_0$ near $w_b$ write
$$
       P=\Phi(z,w,Q),\qquad dQ=G(z,w,Q)\,dz,\qquad
                  G=-(\Phi_Q)^{-1}\Phi_z=O(|w-w_0|).               \tag{3}
$$
Here $\Phi$ is the flow of (2) at constant $z$ with initial value $Q$ at $w_0$. Changing the base within the chart is allowed. In particular $Q$ changes by at most a constant times physical length. At fixed $z,Q$ put
$$
                   F(z,Q,w)=\Re\{\Phi(z,w,Q)(z,\bar z)\}.          \tag{4}
$$
This is a column of four harmonic functions in $w$. Use two extra rows as in Section 2 of the common null vector proof. Their two real derivative columns in $w$ are independent in a small chart. After normalization their physical values give a complex coordinate $Y$, a real analytic local diffeomorphism of $w$ at fixed $z,Q$. Include the extra histories in the state. At a finite-length approach to $L$ with margin in the chart, there is at least a sequence tending to the end on which $R\to0$. Indeed this is the subsequence of first contacts with late rivals in Section 3 there. We can keep the whole chart in the neighborhood where some angle gives a nonzero physical value and the first cosine fiber is nonconstant.

Two details about applying the arc proof will be useful.

**Attainable limits.** From starts with convergent state in this chart consider values attainable as limits on fluid paths of length tending to zero, passing to subsequences. We may restrict the paths to a smaller open value region and impose strict inequalities on physical fields. The limiting $z,Q$ are fixed by (3). On any connected open part of the limiting value region avoiding the joint zeros of (4) and the limiting start, and satisfying the strict inequalities, the attainable limits either fill the part or miss it. This is the rectangle argument of Section 1 of the arc proof. It uses just avoidance of joint zeros on small closed rectangles, so it also applies when there are arcs of zeros elsewhere. One may describe the part in $w$ using the diffeomorphism with $Y$. Path constraints in a free disk can be enforced by taking rectangles with closure inside its image and using the margins. All added lengths tend to zero.

**An isolated joint zero at a contact cannot confine all short extensions.** Suppose a path reaches $L$ with limiting $z,Q$, and a sequence of late marks tends in $w$ to an isolated joint zero there. If no displacement bounded below in the chart were possible along paths of length tending to zero from those marks, then the remaining access would also converge in $w$. As in Section 1 of the straight segment proof, one could take one late mark with a fixed small length allowance and all its extensions confined in a chart about that isolated zero. The second application in Section 1 of the arc proof then gives uniform continuity with positive slack, and Sections 2–4 there give a contradiction. This implication is local. The preceding contact need not belong to the original strip.

Use bounded trial bidisks with room for interior derivative estimates. States arising here from a bounded initial access and uniformly short added paths can always be taken subsequentially convergent in a smaller trial bidisk norm when needed. This follows from boundedness on a larger bidisk by the linear flows (2)–(3) and compact convergence. Throughout we may shrink the chart so the derivatives in $w$ of the holomorphic columns whose real parts occur in (4) have no nontrivial real linear relation as functions of $w$. At $b$ this is the independence argument in Section 3 of the straight segment proof: any annihilating row gives a constant history backwards and an identically zero physical row. Independence persists by finitely many evaluations of real and imaginary parts of those derivatives.

## 2. At almost every original stop, short excursions can only follow zeros

For any fixed linear combination with rational coefficients $u$ of the four rows, and fixed positive rational $H$, discard labels where both signs can be reached on extensions in arbitrarily small physical neighborhoods of the stop, from arbitrarily late marks, with
$$
                         \pm u>H,\qquad \pm u>-H/4
                \quad\text{along the approach for the second inequality}.
                                                                    \tag{5}
$$
These sets are null by Section 6 of the common null vector proof. Indeed for the fixed scalar combination the approximating actual fields still have zero traces on the changed rim and the actual material, and the upper bound on the number of high components applies to any such scalar solution. The countable union leaves a positive length set of good stops. Choose one $b$ also satisfying the common arc theorem.

At $b$ use $w_0=w_b$ and put $F_b=F(z_b,P_b,\cdot)$. On a sufficiently small disk the common zero set is a collection of the branches of a scalar row of least order $m$ at $w_b$. In a power coordinate for that row these are some of the straight zero rays of $\Re\zeta^m$, continued through the center. This follows by the identity theorem on each ray and shrinking to avoid any other zeros there. Every complementary sector has opening at least $\pi/m$.

We claim that, for paths from marks tending to $b$ of added lengths tending to zero that stay in a sufficiently small fixed disk in this coordinate, every limiting value is a joint zero. Suppose otherwise. All degree $m$ terms are real multiples of one harmonic homogeneous polynomial because the rows share a zero ray. Choose a nontrivial real combination canceling that degree. It has finite order $h>m$ by independence. Its leading term has both signs inside each open sector since the width is greater than $\pi/h$. In each sector choose two rays of strict opposite signs of this term. Along the two rays out to a sufficiently small common radius the full combination has the indicated signs, with strict nonzero margins at their tips. Thus one can select a positive rational level $H$, and then a rational row combination $u$, such that the tips have the two signs beyond $2H$ in each sector, and on each ray out to its tip the corresponding signed value is greater than $-H/16$. This uses uniform approximation on just finitely many compact segments.

Take a sequence of paths as in the supposed failure. The entire limiting joint zero set from the smaller closed disk of these paths to the center is contained in the strict region $|u|<H/16$ of the limiting values. Stop the paths on their first passage to a sufficiently small positive distance from the zero set. After extraction this gives a point off the zeros in one sector, reached while $|u|<H/8$. We can make the distance so small that this point connects to a punctured neighborhood of the center in that sector while $|u|<H/8$. Indeed the zero rays have a uniform small tubular neighborhood on the smaller closed disk, and from either side one may follow a ray arbitrarily closely to the center. Use room in a slightly larger chart for this step. From there both chosen signed targets in this sector are accessible with the inequalities in (5), each along its own permitted path avoiding the joint zeros. The attainable-limits argument of Section 1, applied separately with the two strict constraints, gives (5) in arbitrarily small physical neighborhoods at $b$. This contradicts our selection of the label and proves the claim.

## 3. Motion along a zero arc is impossible

We give a local argument that will be used twice. Consider a sequence of starts with convergent state as in Section 1. Suppose that all limits on paths of length tending to zero from these starts in a small chart lie on the joint zero set of the limiting (4). Then $w$ cannot change by an amount bounded below along such paths.

If it could, take a smaller displacement and truncate at the first exit, inside the chart. Along a subsequence the compact traces of the free paths converge in Hausdorff distance to a nontrivial connected compact subset of the joint zeros. This uses compactness of closed subsets of a compact disk. The limit contains a regular subarc: locally the joint zeros are a finite graph of analytic arcs and isolated points, by the scalar harmonic power coordinate and the identity theorem. Equivalently choose a regular point of the nontrivial continuum away from the finitely many vertices, and use a small box meeting just one branch. We can therefore pass to new seeds on the paths tending to a regular point $w_*$ and to subpaths of length tending to zero that move a fixed amount in this regular patch. For example take the first exit from a small box about $w_*$ along the original path or its reverse. Every limiting value on short additions in this patch is still a joint zero by concatenation with the initial subpath. Denote the limiting state there by $(z_*,w_*,P_*)$ and rebase (3) at $w_*$.

Choose a scalar entry $U$ of $R$ with $\mu_j\ne0$ there. We may assume that on a fixed small box the corresponding zero curve of (4) is a single regular analytic graph for all nearby $z,Q$, and at the limiting state all four entries vanish along it. The box can have a larger surrounding coordinate chart with the same properties for the scalar entry. We first derive two uniform requirements for all paths from the new seeds with sufficiently small fixed length allowance in a smaller patch.

**All contacts in the smaller patch have a common arc in the box.** We mean at their limiting parameters $z_e,Q_e$, which exist by (3). If this failed at arbitrarily small lengths along a subsequence of seeds, take such contacts with added lengths tending to zero. Their parameters converge to $z_*,P_*$. In the regular box a parameter pair without a joint arc has only finitely many joint zeros on slightly smaller compact boxes. Use a late sequence of marks on each access tending to one of those zeros, by Section 1. For this individual contact a displacement bounded below on arbitrarily short extensions is possible, by the isolated-zero implication of Section 1. The bound may depend on the contact. By stopping earlier one can attain a limit off the finite zero set. The rectangle argument at this contact then attains any fixed target in the interior of the box away from those zeros, using a connected smaller open region minus finitely many points. Choose one target with nonzero limiting $U$, still in the original chart. For each individual contact take an extension sufficiently short and sufficiently close to this target. Concatenation and diagonal selection give paths of length tending to zero from the new seeds attaining a nonzero limiting value, impossible. Thus for some fixed allowance and all sufficiently late seeds, the contact claim holds. The common arc automatically continues along the scalar zero graph across the box by analyticity.

**Two directions forbid short fluid segments with both ends on the material.** Parametrize the scalar zero curve of (4) by one real graph parameter. Evaluate the other three rows at fixed parameter values on that curve. These are real analytic scalar functions of $z,Q$ near $z_*,P_*$. They vanish at every contact just considered. At least one, say $B(z,Q)$, has a nonzero real derivative in $z$ with $Q$ fixed at the reference state. Here is the reason. If all these derivatives vanished for a given direction $\xi$, along the entire curve the first-order variation of (4) at fixed $w$ would be parallel to the normal derivative column, since the moving graph point cancels the variation. By (6)–(8) of the straight segment proof this means
$$
    \left(\alpha+p\int_0^s L_0(u)\Im(\xi w'(u))\,du\right)
                                        \wedge L_0'(s)=0 .         \tag{6}
$$
Here $w(s)$ parametrizes the curve starting at $w_*$, the holomorphic column of increments along it is $i L_0(s)$, and $\alpha=\Re(C_*\xi)$. Formula (6) applies because the limiting parameters are rebased at $w_*$, $R_*=0$ and the anchored identities persist under limits. The values of $L_0$ span at least two real dimensions by the independence in Section 1. Comparing their first two different Taylor orders as in Section 3 of that proof gives $\Im(\xi w'(s))=0$. This cannot hold for two independent choices of $\xi$. Thus a $B$ with the stated derivative exists.

Choose two nonparallel physical directions on which that derivative is bounded away from zero. On a short straight segment in either direction, followed along the chosen lift, the derivative of $B$ is the derivative in $z$ plus the contribution from $G$ in (3). At the reference mark $G=0$. By shrinking the patch and length allowance the derivative thus has fixed strict sign along the segment. Two contacts at its ends are impossible because $B$ has zero limits at both. It suffices to reach an interior point with room to append both halves on the same determination. No convergence of $w$ at the ends is required.

**Application of the energy estimate.** Choose a real linear combination $V$ of the extra physical rows, with a subtracted constant, so that $V=0$ at the limiting seed and the free derivative of $U+iV$ there is the complex-linear map $\eta\mapsto\mu_{j,*}\eta$. This is possible by independence of the extra two rows. The fields are single valued. Near the reference, their physical derivatives are given by (2), with $dw=W'\,dz$. Thus the two real gradients form, up to bounded terms and an error at most $\epsilon |W'|$, a conformal differential of size $|\mu_{j,*} W'|$, where $\epsilon$ is as small as needed. In particular
$$
     |\nabla V|\le C(1+|\nabla U|),\qquad
     |\nabla U|^2+|\nabla V|^2\le C\det D(U,V)+C .
$$
The energy estimate requires control of the stream integral as well. Take $\phi$ as in (2) of that proof centered at the physical seed, with $\phi=1$ there. With the convention $*dx_1=dx_2$, $*dx_2=-dx_1$, the stream differential is $\phi *dU-U*d\phi$. For the complex evaluation $S=P_j(z,\bar z)$ one has
$$
       *dU=\Im(C_j\,dz+\mu_j\,dw)
           =\Im\{dS-(P_j)_y\,d\bar z+\overline{(P_j)_y}\,dz\}.
$$
Consequently its weighted stream integral along any of our paths of length $<r$ satisfies
$$
                T_\gamma=\Im(S_{\rm end}-S_{\rm start})+O(r).      \tag{7}
$$
For the factor $\phi$ integrate $\phi\,dS$ by parts, using bounded values and length. This estimate is independent of the amount of motion in $w$.

Here are the choices of scales. In a small disk $|w-w_*|<\delta$ one has at both endpoints, for a sufficiently late seed,
$$
  U+iV=\mu_{j,*}(w-w_*)+O(\delta^2)+O(r)+o(1),\qquad
  \Im(S-S_*)=\Im(\mu_{j,*}(w-w_*))+O(\delta^2)+O(r)+o(1),
$$
where $o(1)$ is in the seed index, by (3). Take the disk well inside the regular patch used above, small enough that the given subpaths reach outside it. Set $b_0=|\mu_{j,*}|\delta/4$. Choose $\delta$ first, then the fixed allowance $r$ sufficiently small and the seeds sufficiently late, so the errors in (7) combined with the last estimates give $|T_\gamma-V|<b_0/40$ and the linearization error is $<b_0/40$. Also $|U|<b_0/10$ throughout paths in the disk of length $<r$. Otherwise a sequence with $r\to0$ and late seeds gives a nonzero limiting value in the patch, contrary to the hypothesis on short paths. Hence while $|V|<b_0$ the $w$ disk cannot be left. Restrict to those paths. The primitive conditions in the energy estimate hold with $b=b_0$, $a=b_0/3$ and $a_1=b_0/30$. The subsequence condition for $U$ at a contact follows from Section 1. The two forbidden directions were just established. Thus the [energy estimate at a zero edge](energy-at-a-free-zero-edge.md) prevents reaching even $|V|=b_0/2$ in length tending to zero. Yet the given subpaths must pass this level before leaving the disk. This proves the local argument of Section 3.

## 4. A controlled neighborhood and all its contacts

By Sections 2–3 the state stays arbitrarily close to the original stop $b$ along all sufficiently short paths from sufficiently late marks of the original access. Indeed apply Section 3 to any violating sequence truncated at the first small displacement. Choose one such late mark and a small fixed length allowance $r$, including the rest of the original access with length $<r/4$. We may keep every lift in a strictly smaller chart than the one where all the equations hold. Call the positive difference between the allowance and the length used the slack.

There is uniform continuity of the lifted state on short added paths with any fixed positive slack. To see this take a supposedly violating sequence, with convergent starting states after extraction as in Section 1. At the limiting $z,Q$ consider the set of attainable short-path limits in the larger free disk. It lies inside a strictly smaller disk, since all these paths have slack. If it contains a point off the joint zeros, different from the limiting start, it fills that component of their complement, omitting the start, by Section 1. Removing one point from an open connected plane domain leaves it connected. Every component here reaches arbitrarily near the outer circle: otherwise a nonconstant harmonic entry with zero boundary values on a relatively compact component would be identically zero by the maximum principle. This contradicts confinement. If the starting point itself is off the zeros, a nontrivial change gives another point off them by intermediate distances. In the remaining case all limits are joint zeros, and Section 3 again forbids any change bounded below. The coordinate change and (3) give the full state conclusion.

In particular every reached contact with positive slack has limiting state and $R=0$, and $R$ tends uniformly to zero near the material with fixed slack by taking the short segment to a nearest point. No such contact has an isolated common zero in (4) at its own mark, by the isolated-zero implication of Section 1. Thus every such contact has a common arc. Analytic extension of the four physical rows through a reached contact along its access remains impossible by Section 2 of the arc proof.

If $\mu=0$ at every contact, the last case in Section 3 of the arc proof applies directly. To specify the logic, take the smallest positive $m$ for which $A^{(m+1)}(w)-\partial_y^{m+1}P(z_0,w)$ is nonzero in the first cosine row at some contact. It exists by nonconstancy of that frozen scalar. The real and imaginary parts of the preceding derivative difference vanish at all contacts and have independent free-coordinate derivatives at the selected one, since $\mu=0$. The two-equation argument in that proof gives $T=0$ and $C=0$ there and locally at all reached contacts. The path-metric extension and grid proof in Section 4 there gives the forbidden analytic continuation. These steps require the uniform continuity just proved and the two contact equations, with no isolated-zero hypothesis once the equations are obtained.

We may therefore start again near a reached contact with $\mu_j\ne0$. Take a smaller neighborhood with room in length, by uniform continuity. All its contacts satisfy the scalar graph identities of Section 3 because each has a common arc continuing across the regular box. In particular one real equation $B(z,Q)=0$ has a nonzero derivative with $Q$ fixed, with base at this contact. In coordinates with the vertical direction normal to its real kernel in $z$, on any sufficiently short connector between contacts in this neighborhood,
$$
                      |\Delta z_{\rm vertical}|\le\epsilon l ,      \tag{8}
$$
where $l$ is the connector length and $\epsilon<10^{-3}$ can be secured by reducing the neighborhood. Indeed integrate $dB$ along the connector. Its $z$ derivative is uniformly close to the fixed nonzero functional, and $dQ=G\,dz$ has arbitrarily small coefficient. Use the zero limits at the two ends. The estimate also holds for two accesses from a common interior point with the same initial determination, by reversing one lift.

## 5. Excluding a local graph, with and without gaps

Apply the elementary geometry in Sections 3–4 of [the all-orders proof](all-derivatives-at-limiting-pairs.md) to (8). We recall how it is used. Center a small square at the contact, choose a late interior point very close to it in access length and go vertically to one horizontal edge without hitting material, possible by (8). Call the edge the top. Its entire length is reached by comparison with the center contact. First hits down from the top lie in the middle strip. Their heights are Lipschitz on the closed set of columns with hits, since an ascending segment of slope greater than one from just above a lower hit to a higher one would contradict (8) at its first contact. All these lengths have fixed slack by choice of the square.

If empty columns are dense, comparison of two points in one column using a nearby empty column shows the material is contained in this one Lipschitz graph. Both sides are reachable with short paths through gaps. The box argument of Section 4 of the all-orders proof applies: on a small closed fluid loop the change of $Q$ is $o(l)$ since $G$ has uniformly small oscillation and $\oint dz=0$. Single-valuedness of $Y$ gives the same estimate for changes of $w,P$. Green integrals of the physical rows around boxes with sides in gaps are $o(l)$ by the differential identity (11) there, with $l$ the perimeter. Disjoint boxes of bounded total perimeter and vanishing total area give analytic extension through the graph by the weak Helmholtz equation. This is forbidden.

Otherwise there is an interval of hits. On a smaller interval choose the lifts by vertical access from the top. They are consistent on the upper fluid side by continuation, and continuous up to this Lipschitz graph by Section 4 and short connectors above the graph. Fix any mark of the interval and rebase (3) at its $w$ value. Join to neighboring marks with connectors of length $O(|\Delta z|)$ just above the graph, allowing endpoints by limits. Along these connectors $G=o(1)$ since $G=0$ at the reference state and the states converge uniformly to it. Thus
$$
                        \|\Delta Q\|=o(|\Delta z|).
$$
Take a limiting unit direction of the displacements. Every neighboring contact has a common arc through the regular box. The variation and two-order calculation of [Sections 2–3 of the straight segment proof](straight-zero-segment-at-limiting-pairs.md) therefore apply. In detail, after division by $|\Delta z|$ the first-order variation must be parallel to the normal derivative column, by the implicit function theorem for the regular scalar zero graph. This is exactly (6), forcing the zero arc at the reference mark to be straight. There is no exceptional set in this argument on the interval.

The resulting pairs of lines can take only finitely many values on a smaller closed interval by the [reflection proof](finite-reflection-lines-at-limiting-pairs.md). Although these marks came from physical accesses, the finiteness calculation there uses only bounded marks, the same edge determination in a fixed free disk, the entire histories and the straight zero identity. Those hold here: the short continuations stay in that disk, and each terminal history is entire in the trial variables with growth $Ce^{C\sqrt{|y|}}$ for bounded $x$. For this last assertion, (3) on a finite physical path gives bounded histories on every fixed larger bidisk up to contact. More explicitly subtract the frozen motion by writing
$$
   \Phi(z,w,Q)(x,y)=Q(x,y)+
            \int_{w_0}^{w} \mu^0(v)J(x-z,y-v)\,dv .
$$
The integration uses a straight segment in the free disk, not the winding path. In $\Phi_z$ the added terms are kernels and their first derivatives with bounded coefficients from the fixed evaluation bidisk. Applying the inverse of $\Phi_Q$ by reverse frozen transport adds the same type of kernel integral with bounded coefficients. Thus $G$ has the indicated entire extension and growth uniformly along the added physical path, by the factorial-square kernel series. Integrate (3) and use the initial history from the original finite access. This justifies the estimate even without a length bound in $w$.

The physical graph over the interval is therefore contained in a finite union of straight lines. One of those lines contains a nonempty open subarc, since the preimages are finitely many closed sets covering an interval. On this subarc all four continued physical rows are zero, with continuous limits from the fluid side. Each solves the Helmholtz equation there, so extends analytically by odd reflection across the line. For instance solve the Dirichlet problem in a sufficiently small disk with the odd boundary values and use uniqueness in the upper half disk, taking the radius below the first eigenvalue threshold. This contradicts the continuation obstruction in Section 1.

All alternatives have led to a contradiction, proving that (1) is finite.

**What worked.** A combination of the measured rows changes sign on both sides of a possible zero arc. Planar separation first confines rapid changes to the zeros themselves. The energy estimate then excludes rapid motion along them. This gives enough control at nearby contacts to turn the finitely many possible reflection lines into an actual physical straight segment.

**Where this stops.** The proof uses the entire family of competing pairs to identify continuations and force the contact identities. It cannot begin with only one isolated pair. It is planar and gives no bound for the number of exceptions uniform in $D,k$.

[Finite checks](check_arbitrary_planar_pairs.py) cover the sector argument, the transverse derivative test and the stream integral for a model history. These check local calculations only.
