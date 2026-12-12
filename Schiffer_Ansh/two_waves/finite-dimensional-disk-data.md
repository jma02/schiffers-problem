# A finite bound for disk arrays in a space of far fields

Fix $k>0$ in the plane. Let $D$ range over all nonempty finite unions of open disks of positive radii with pairwise disjoint closures. No bounds are placed on their numbers, radii, positions or positive gaps. The incident direction $d\in S^1$ can also vary. Use the full complex sound-soft far field.

**Theorem.** For any complex affine space $V$ of functions on $S^1$ of finite dimension $r$,
$$
       \#\{(D,d):u_D^\infty(\,\cdot\,,d)\in V\}\le 2^r.              \tag{1}
$$
In particular a single pattern determines both the disk array and its incident direction in this class. The bound also applies to the number of arrays for two prescribed waves when their **pairs** of patterns lie in an affine space of dimension $r$, by projection onto the first coordinate.

This improves [countability for two waves](two-waves-in-any-finite-dimensional-space.md) to a finite bound in this geometry, using just one column. It is a statement about all the arrays giving data in a space, even when their data are different.

## 1. A disk and direction detected in a linear relation

Take any finite family $(D_i,d_i)$ and scalars $b_i$ such that
$$
                \sum_i b_i u^\infty_{D_i}(\,\cdot\,,d_i)=0 .         \tag{2}
$$
In the union of their disk lists choose a disk $B=B(c,a)$ **maximal under inclusion**. Fix a direction $d$. We will prove
$$
                   \sum_{i:\ B\text{ is a disk of }D_i,\ d_i=d}
                        b_i=0 .                                    \tag{3}
$$
Disks from different arrays may overlap. In particular the center $c$ can be a limit of infinitely many reflected centers from some other array. Sections 2 and 3 address precisely this issue.

Here is why (3) suffices. Consider a finite set of distinct pairs with patterns of affine dimension at most $r$. If it has more than one member, choose an inclusion-maximal disk that occurs in some but not all arrays. Such a disk exists if the arrays differ. Indeed choose a largest radius among disks with varying membership. A disk strictly containing it cannot be common, by disjointness in the array containing the smaller one. If all arrays coincide, choose any one of their disks. In either case choose $d$ from a member having the chosen disk. The indicator of membership in the sum in (3) now takes both values zero and one.

By (3) that indicator is a well-defined complex linear functional of the pattern on the span of the finite family. Thus the two nonempty subfamilies lie in parallel slices of affine dimension at most $r-1$. In dimension zero the split is impossible. Induction gives at most $2^r$ members. Applying the bound to every finite subset proves (1).

## 2. Paths past the reflected centers

Identify the physical plane with $\mathbb C$. In each array separately use inversion $S_i(x)=c_i+a_i^2/(\bar x-\bar c_i)$ in its disks $B_i=B(c_i,a_i)$, here indexed within that array. As in the [disk continuation proof](../scratchpad/disk-array-schottky.md), take all reduced words $g$ in the inversions, including the identity. The closed exceptional set on the sphere is
$$
                  \Sigma=P\cup\Lambda,\qquad P=\{g(\infty)\},
$$
where $\Lambda$ consists of the limits of the infinite words. The root tile is the exterior of the disks on the sphere, with its edges included. Its images under the words tile the complement of $\Lambda$. Each tile has one marked point $g(\infty)$ in its interior, isolated in $\Sigma$. Edges are the boundaries of the closed disks
$$
           S_{i_1}\cdots S_{i_{l-1}}(\overline B_{i_l}),
           \qquad l\ge1,\quad i_j\ne i_{j+1}.                      \tag{4}
$$
We use physical positions for both characteristic coordinates, conjugating them when working in the second coordinate.

We give the quantitative geometry needed below. Inside each disk (4) the next disks, called its children, and its mark are separated from one another and from its rim by at least a fixed positive fraction of its diameter. Each child's diameter is also bounded below by a fixed positive fraction of that diameter. Indeed these assertions hold for the finite configurations in the original disks. The prefix map in (4) has uniformly bounded distortion of distances up to a common scale on $\overline B_{i_l}$. For a nonempty prefix its pole lies in the previous disk $\overline B_{i_{l-1}}$ since the inverse word applied to infinity starts with that letter. The ratio of maximum to minimum distance to the pole is uniformly bounded by separation of the original disks. Apply the distance formula for a Möbius map or its conjugate. All constants here may depend on the finite array. In particular diameters tend to zero geometrically.

Two consequences will be useful.

* For every sufficiently small $\delta>0$ the finite part of $\Sigma$ has a finite cover by closed disks of diameter at most $\delta$, separated by at least $b\delta$ with $b>0$ independent of $\delta$. Stop each branch at the first disk of diameter at most $\delta$ and include the preceding marks as singleton disks. The separation follows by going back to the first split or the preceding mark. For distinct original disks use their fixed gap.
* Distinct edges are separated by at least a fixed fraction of the larger diameter. For nested edges use separation from the larger rim, and for other edges use their first split. A bounded region of diameter $C\rho$ therefore meets at most a bounded number of edges of diameter at least $c_0\rho$ for any fixed $C,c_0>0$, by packing.

Fix a small open angular sector at $c$ of width less than $\pi/2$. For all sufficiently large $j$ put $\rho_j=2^{-j}$. There exist points $x_j$ inside the sector with $\rho_j<|x_j-c|<1.1\rho_j$ and a single polygonal path through the successive $x_j$ with the following properties. The piece from $x_j$ to $x_{j+1}$ stays in the sector with
$$
 \rho_j/4<|x-c|<2\rho_j,\qquad
             \operatorname{dist}(x,\Sigma_i\setminus\{\infty\})
                     \ge b_0\rho_j\quad\text{for every array }i,     \tag{5}
$$
for a fixed $b_0>0$. It has a bounded number of segments and crosses a bounded number of tile edges, independently of $j$. Join the first point to a fixed common exterior base by a fixed initial path off all the exceptional sets.

Here are construction details. Start with a ball of radius a small fixed fraction of $\rho_j$ about a point on the middle ray at distance $1.05\rho_j$. To avoid one exceptional set, inside a ball of radius $s$ take the cover above with $\delta=s/10$. If the central half-ball meets no disk, keep a smaller concentric ball. Otherwise a disk touching that half-ball has room on its outer side for a ball of radius a fixed positive fraction of $s$, a positive fraction of $s$ away from the whole cover, by separation. Repeat for the finitely many arrays, and choose $x_j$ in the last ball. This gives uniform clearance at the endpoints. The starting balls may be taken small enough that joining consecutive points by a segment leaves a fixed fractional margin in the specified sector and annulus.

Modify each joining segment successively for the different arrays. Use the cover with $\delta$ a sufficiently small fixed fraction of $\rho_j$ relative to the current margins and endpoint clearance. Enlarge its disks by $b\delta/4$ in radius, decreasing $b$ to at most one. Replace passages through the enlarged disks by arcs on their rims. The detours move by at most $2\delta$, preserve positive fractions of the old margins and gain clearance $b\delta/4$ from the current set. Only a bounded number of the enlarged disks can meet the working region by packing. Approximate the arcs by boundedly many segments with error less than half the new clearance and small compared with the other margins. This construction iterates through finitely many arrays with constants independent of $j$. The same detours at sufficiently small fixed scales supply the initial path. Crossings can be made transverse away from vertices by small perturbations, choosing endpoints inside the available balls off all edges. By (5), any edge met on a piece has diameter at least $b_0\rho_j$ since its disk contains a mark. The second packing observation and the segment count give the claimed crossing bound.

## 3. Growth at an accumulation point along this path

Let $z=x_1+ix_2$ and $\zeta=x_1-ix_2$ be independent complex variables. At the common physical base $z_0,\zeta_0=\bar z_0$, take the two traces of a scattered field $w$,
$$
                   f(z)=w(z,\zeta_0),\qquad g(\zeta)=w(z_0,\zeta).
$$
For the moment consider an array with $c\in\Lambda$. We claim that on the path above,
$$
                 \log^+|f(x_j)|\le C(1+j)^2.                        \tag{6}
$$
The same holds for the opposite trace at the conjugate point on the conjugate path. It matters that this estimate covers a growing number of edge crossings.

First, every image of the path up to $x_j$ by any word of this array stays in a fixed bounded set and has length at most $C(1+j)$. For a nonidentity word write it as $u+v/(x-p)$ or $u+v/\overline{(x-p)}$, where $p$ is the pole in physical positions. The pole and $u$ are finite marks, hence uniformly bounded. The image of $c$ belongs to the bounded invariant set $\Lambda$ and $p\ne c$. Thus $|v|\le C|p-c|$. Along the path $|x-p|\ge b'|x-c|$ by (5), also on the fixed prefix with a changed constant. Consequently $|p-c|\le C|x-p|$, so the image stays bounded and the derivative in absolute value is at most $C/|x-c|$. Each dyadic piece has length $O(\rho_j)$ at its own scale. Integration proves the length estimate, also valid for the identity.

We detail how to use these bounds in the [first crossing continuation](../scratchpad/all-soft-disk-arrays-path-induction.md). Put $p_0=k^2/4$ and $R(u,v)=\sum_{l\ge0}(-p_0uv)^l/(l!)^2$. At any physical anchor $(z_*,\zeta_*)$ in the root tile, with the traces now based there, we have
$$
\begin{aligned}
 w(z,\zeta)={}&f(z)+g(\zeta)-w(z_*,\zeta_*)R(z-z_*,\zeta-\zeta_*)\\
 &+\int_{z_*}^{z} R_u(z-s,\zeta-\zeta_*)f(s)\,ds\\
 &+\int_{\zeta_*}^{\zeta} R_v(z-z_*,\zeta-t)g(t)\,dt .              \tag{7}
\end{aligned}
$$
This follows by checking the two traces and $w_{z\zeta}=-p_0 w$. The formula holds on the lifted paths of continuation. All kernels here are bounded on bounded sets.

Let $L=C(1+j)\ge1$ bound lengths of every transformed subpath. In the root tile the two traces along any initial part of length at most $L$ are bounded by $C(1+L)$, uniformly in the physical anchor on the bounded part in use. Indeed the Green formula uses contours a fixed distance inside each disk by analytic continuation across its circle. The two characteristic factors stay bounded and a fixed distance from zero there. The continued logarithm changes by at most $CL$ by integration of its derivative. The Hankel kernel and source derivative are affine in that logarithm with bounded coefficients.

At the first crossing reanchor at the crossing point using the physical prefix for both variables. The continued germ there is the physical one since the simultaneous conjugate path lies in the root. For an edge $i$ the continued wall equation is
$$
             w(z,J_i(z))=-I(z,J_i(z)),\quad
             J_i(z)=\bar c_i+a_i^2/(z-c_i),\quad
             I(z,\zeta)=\exp(ik(\bar d z+d\zeta)/2),                 \tag{8}
$$
where the unit vector $d$ is written as a complex number. For the opposite coordinate interchange the roles. The inverted remainder begins on the root side and has one fewer crossing because the inversion permutes the edges. If the opposite trace along it is bounded by $M$, (7) and (8) bound the desired reanchored trace by
$$
                 C(1+L)(1+M)\exp(CL).
$$
Indeed the unknown integral has bounded kernel and Gronwall's inequality applies in path length. The incident term is bounded because both arguments stay bounded. To restore the original anchor use (7) with the opposite argument following the reversed physical prefix. That trace has the root estimate above and the original-coordinate trace is the one just bounded. This costs at most another factor $C(1+L)^2$ after adding 1 to the bound. Following the prefix and its reverse in the opposite argument cancels its continuation exactly.

At every reduction the remaining path is a word image of a suffix of the original path, so the same size and length bounds apply. With $O(1+j)$ crossings and a factor at most $\exp(C'(1+L))$ per crossing for one plus the supremum, this proves (6). In particular this logarithmic growth is $o(1/|x_j-c|)$.

## 4. Separating the terms in the relation

We recall the isolated point results of [Experiments 2 and 3 of the disk proof](../scratchpad/disk-array-schottky.md). A change of continuation path for a scattered trace changes it near a finite isolated mark $c$ by at most $C_\epsilon e^{\epsilon/t}$ on a fixed turn, for every $\epsilon>0$, where $t=|z-c|$. At a finite mark inside a disk $B(c_i,a_i)$ the upper rate
$$
       \limsup_{t\downarrow0}t\log^+\max_{\theta\text{ in one turn}}
                                 |f(c+t e^{i\theta})|
       \le (k/2)(a_i-|c-c_i|)^2                                     \tag{9}
$$
is strictly below the right side unless the mark is that disk's center. In particular if the chosen disk $B(c,a)$ is absent, the rate is strictly below $ka^2/2$ by maximality. At a regular point a fixed branch is bounded. For these assertions the path of Section 2 eventually stays on a fixed angular sector about $c$, so the turn and branch can be fixed once and for all for each such array. Only arrays with $c\in\Lambda$ required (6).

We need more than the rate for arrays containing $B$. Write $J(z)=\bar c+a^2/(z-c)$ and denote the incident wave in (8) for direction $d_i$ by $I_i$. Put
$$
             H_i(\theta)=\Re(ikd_i a^2 e^{-i\theta}/2),\qquad
             z=c+t e^{i\theta}.
$$
On a closed angular interval on which $H_i$ is positive, we claim
$$
                        f_i(z)=-I_i(z,J(z))(1+o(1))                 \tag{10}
$$
uniformly in angle. More generally, on any closed interval in a turn and for any $h>\max(0,\max_\theta H_i(\theta))$ over that interval, $|f_i(z)|\le C_h e^{h/t}$.

To verify these claims take first the path from the root across the chosen circle whose inverted tail goes to infinity in the root, and use (7) with the original fixed base. Along this lifted graph (8) holds. The opposite scattered trace on the inverted ray grows at most as $C e^{C/\sqrt t}$ by its exterior Green formula with one coordinate fixed. Its integral in (7), the base term and the part of the first integral over fixed compact initial paths are bounded by $C(1+1/t)^C e^{C/\sqrt t}$. Indeed the series of $R$ and its derivatives are bounded by a polynomial in $1+|u|+|v|$ times $\exp(2\sqrt{p_0|uv|})$, and here one argument stays bounded. A fixed angular sweep at the initial small radius supplies uniform constants. The remaining radial integral in the first variable has kernel bounded at input radius $s\in[t,t_0]$ by
$$
                     C t^{-1} e^{C\sqrt{(s-t)/t}} .
$$
After multiplying by $e^{h/s-h/t}$ its integral is $O(t)$ for $h$ bounded below by any fixed positive number. On $[t,2t]$ use $1/s-1/t\le-(s-t)/(2t^2)$, and on the rest use $1/s-1/t\le-1/(2t)$. The weighted supremum of $f_i$ with weight $e^{-h/t}$ is therefore bounded by absorption on a small terminal segment, initially truncated away from zero and then extended by taking the limit. This proves the upper estimate. On a positive interval use instead $h=H_i(\theta)$ separately on each ray. The weighted radial integral is then $O(t)$ and all other terms except the incident wave tend to zero after weighting. Since $e^{-h/t}|I_i(z,J(z))|$ is bounded away from zero and infinity there, (10) follows. The change-of-path bound quoted before (9) preserves both conclusions on every fixed branch.

Now choose the middle ray of the sector so that $ikd e^{-i\theta}/2=k/2$. For an array containing $B$ and with a different direction, $H_i(\theta)<ka^2/2$ on that ray. For the remaining isolated marks from arrays missing $B$, use (9). There are finitely many arrays. Thus one can take a narrow sector on which the target $H(\theta)=\Re(ikd a^2 e^{-i\theta}/2)$ is positive and uniformly larger than all those competing upper bounds, shrinking the sector before constructing the path. For arrays with $c\in\Lambda$, (6) suffices on this path.

By (2) and Rellich's lemma the linear combination of scattered fields vanishes near the common physical base. Real analyticity gives the same identity for their complexified germs and hence for the traces on the common path. Divide $\sum_i b_i f_i(x_j)=0$ by $-I(x_j,J(x_j))$ for the chosen direction. By (10) exactly the terms indexed in (3) have quotient tending to one before multiplication by $b_i$. All other quotients tend to zero. This proves (3) and the theorem. $\square$

**What worked.** Comparing two equal traces lets one use isolated singularities one at a time. In a linear relation several traces with singularities accumulating at the tested point could cancel one another. The common paths and (6) control them individually. The coefficient in (10) then gives a zero-or-one test and the finite bound.

**Independent check.** The [circular series calculation](check_disk_indicator.py) uses $k=a=1$, $c=0$, $z=it$ and fixed opposite coordinate $2$. For $d=1$ the error of the quotient in (10) from one decreases from about $0.0242$ at $t=0.04$ to $0.00255$ at $t=0.005$. At the last point the quotients using the same divisor for directions at $60$ and $180$ degrees have moduli below $2\cdot10^{-22}$. This tests the sign, normalization and angular selection at an isolated center. The proof of (6) is analytic and is not tested by a single disk.

**Scope.** The argument uses exact inversion in each disk. It does not treat a fixed arbitrary central solid with disks outside it, since reflections of that solid can obstruct the paths. It also does not compare a disk array to a general sound-soft obstacle. The bound $2^r$ need not be sharp.
