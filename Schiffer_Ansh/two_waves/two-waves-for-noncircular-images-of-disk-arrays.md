# Two waves for noncircular images of disk arrays

We extend the [two-wave theorem for disk arrays](any-two-directions-for-every-planar-disk-array.md). We use circles in an auxiliary coordinate to construct and compare solutions for curved physical walls. We give a family with four **noncircular** walls below.

## 1. The condition on a conformal map

Let $K_i=\{|z-c_i|\le a_i\}$ be finitely many pairwise disjoint closed disks, at least two, and let $G$ be their open exterior including infinity. Write
$$
                 I_i(z)=c_i+\frac{a_i^2}{\bar z-\bar c_i}.
$$
For each infinite list of indices with consecutive indices distinct take the point in the nested disks
$$
             K_{i_1},\quad I_{i_1}(K_{i_2}),\quad
                I_{i_1} I_{i_2}(K_{i_3}),\quad\ldots .
$$
The diameters decrease at least geometrically up to a constant since each inversion contracts every other disk by a uniform factor $\rho<1$. Denote the compact set of all these points by $\Lambda$. Removing it leaves the exterior and its successive reflected copies joined along the circles, including the images of infinity. Indeed the children left inside each disk after removing the adjacent reflected exterior are just the next disks in this construction. Distinct children have disjoint closures.

Let $f$ be regular and one-to-one on the closed exterior, with $f(z)=az+O(1)$ at infinity, $a\ne0$. Suppose it is single valued and holomorphic on $\mathbb C\setminus\Lambda$ and extends Hölder continuously on bounded parts of the plane, with some exponent $\eta>0$. We need injectivity and nonzero derivative only on the closed original exterior. Write $f^\#(z)=\overline{f(\bar z)}$.

Use independent parameter planes with circles centered at $c_i$ and $\bar c_i$, respectively. A step from the first to the second means $z\mapsto\bar c_i+a_i^2/(z-c_i)$, and in reverse $w\mapsto c_i+a_i^2/(w-\bar c_i)$. Start in either plane at **physical** coordinate $S$ near infinity. Take the inverse of $f$ or $f^\#$ on the corresponding exterior, make a finite reduced list of steps, then apply the physical map of the ending plane. Write $X_j(S)$ for the result after $j$ steps of the list. Thus
$$
             X_0=S,\qquad X_j(S)=u_j+v_j/S+O(S^{-2})\quad(j\ge1).
$$
The numbers depend on the starting plane and the ordered list in order of application. The condition is
$$
         v_1\ne0,\qquad |v_l|\ne |v_1|\quad\text{for each reduced list of length } l\ge2 .       \tag{1}
$$
In the second comparison the first step is that of the same list. The coefficients are just first derivatives in $1/S$. For example starting in the first plane, $v_1=a a_i^2(f^\#)'(\bar c_i)$. The test reduces to finitely many comparisons given an upper bound in (2) below and the finitely many first coefficients.

**Theorem.** Let $D$ be the solid with exterior $f(G)$, ignoring infinity in physical space. Under (1) and the conditions above, for every $k>0$ and any two prescribed distinct directions, including opposites,
$$
 u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
      \quad(\hat x\in S^1,\ j=1,2)\quad\Longrightarrow\quad D=D'
$$
for every admissible bounded $C^2$ sound-soft competitor with connected exterior.

This includes sufficiently small Hölder perturbations $f(z)=z+h(z)$ with $h$ as above, regular at infinity. For such perturbations require the uniform and Hölder norms of $h$ small on a fixed large disk containing the $K_i$ and a neighborhood of them. Indeed for some fixed large $S_0$ and all reduced lists,
$$
  |X_j(S)-u_j|\le C \rho^{\eta(j-1)} |S|^{-1},\qquad
  |X_j'(S)|\le C \rho^{\eta(j-1)} |S|^{-2}
                        \qquad (|S|\ge S_0,\ j\ge1).                      \tag{2}
$$
The parameter map after $j$ steps sends a fixed neighborhood of infinity into a region of diameter $O(\rho^{j-1})$, by the disk contractions. The oscillation of the physical map there is $O(\rho^{\eta(j-1)})$. Apply Cauchy's estimate in $1/S$ on a smaller fixed neighborhood. This proves (2). The constants can be chosen uniformly for the small perturbations by Cauchy's estimates near infinity and regular inversion there. For the identity map the inequalities (1) are strict by contraction. For each of the finitely many short lists they persist by continuity of derivatives away from $\Lambda$. The long lists are handled by (2). Regularity and injectivity on the original closed exterior persist by uniform approximation with derivatives on a collar, using Cauchy there and compactness on the sphere.

## 2. Transfer of the scattering argument

Use the same double $Y$ of the **parameter** exterior and the same punctures $p_z,p_w$ as in the disk array theorem. We detail which estimates depend on the physical coordinates. The copies of $G$ in the two reflected parameter domains cover $Y$ after gluing and deleting the indicated points over the punctures, as in Section 1 of the [reflection construction](every-finite-disk-array.md). Use the actual coordinates $f(z),f^\#(w)$ on these domains. In local coordinates the mixed equation becomes
$$
                U_{zw}=-(k^2/4) f'(z)(f^\#)'(w)U .
$$
The characteristic formula (3) of the reflection construction uses physical coordinate differences in its kernel, integrating against the differentials of the physical coordinates. No division by a derivative is needed. At the first crossing of a parameter circle by a path, pair the opposite trace with the conjugate physical path to that crossing, followed by the reflected parameter path. The native boundary identity holds there since the two coordinates on the circle are conjugate physical values. The reflected continuation crosses one fewer seam. Hence the same Volterra induction gives continuation on the product of the universal disks. Different histories may give different traces, but each reduced list has a single actual coordinate function by single-valuedness.

Here are the details for the bounds used to select a graph in the [fixed-end argument](any-two-directions-for-every-planar-disk-array.md).

* On compact prefixes the physical lengths are $O(1+\ell)$ for unfolded compact length $\ell$, also on the intermediate reflected paths. In a compact part of the original closed exterior away from infinity, use finitely many parameter disks with slightly larger disks still off $\Lambda$ and avoiding every reflected infinity. Such disks exist because the reflected infinities accumulate only at $\Lambda$. Each reduced map is holomorphic into a bounded set there, uniformly on the smaller disks. To see uniformity including collars, on the original exterior a nonempty list lands inside its final parameter disk. On a first reflected neighbor, cancel a first step if appropriate, then apply the same bound to the remaining list from the unfolded neighbor. In the empty case the unfolded compact portion avoids infinity. Use small collars meeting only these tiles. Apply Cauchy's estimate to the bounded physical compositions. These bounds apply to unreduced paths too since adjacent retracings cancel in the parameter coordinates. Auxiliary initial conjugate portions are of bounded length per crossing plus the original path lengths. Thus the compact Gronwall costs have positive logarithm at most a polynomial in $M$, the compact path and crossing bound of the fixed-end proof.
* On terminal rays use the actual $S$ instead of the original parameter coordinate at infinity. This is an invertible change near the puncture, with reciprocal a local parameter. The lift heights change by $O(1)$, and the compact cost changes by at most fixed factors and a bounded terminal adjustment. On the reduced tail (2) replaces the summable derivative bounds for the inversions. In particular on a ray from radius $s$ to $t$ the bounded coordinate difference is at most $C\rho^{\eta(j-1)}(1/s-1/t)$. The integral operators (3)–(4) of the [direct and reflected comparison](one-direct-and-one-reflected-end-for-opposite-waves.md) are unchanged with these new coordinate functions. For a bounded differentiated coordinate their kernels are bounded by $C\rho^{\eta(j-1)}t s^{-2}\exp(C\sqrt{(t-s)/s})$. When the differentiated coordinate is large it is the exact variable $S$ and the other is constant up to $O(1/S)$, so the inverse constant convolution gives the same residual $O(1/t)$ kernel as there. These bounds prove both the fixed-history square-root estimates there and the uniform positive-rate estimates of Section 2 of the reflection construction. In the latter the relative errors of the transfers after reduction are summable by $\sum_j\rho^{\eta(j-1)}<\infty$. Retraced homogeneous transfers cancel exactly. None of the bounds uses a lower bound on the derivative of a long list.
* In particular on a growing sector the reflected contribution with starting coefficients $A,B$ has leading term $(-1)^l e^{A S+B u_1}$ and relative error $O(1/|S|)$ when the final opposite coordinate is of comparable or smaller size. The direct contribution is the full plane. The constants multiplying the leading exponentials and their reciprocals are bounded because all $u_j$ are bounded. All estimates with the compact prefix errors in Sections 1–2 of the fixed-end argument therefore hold. The actual translations for the characteristic anchor can be made at one real physical exterior point $b$ in both coordinates.

Assume an off-circle arc in the parameter planes has been reached on a physical continuation, with conjugate parameter coordinates. Start with the first projection in a specified direct lifted end, writing $T$ for its physical coordinate. We verify that a reflected partner in a growing direction would force an original circle. This is exactly the exclusion (4) in the fixed-end argument for opposite directions. For nonparallel directions take the larger of the signed rates over both illuminations. It is always at least a fixed positive multiple of the largest size, since each pair of real linear forms spans the dual plane.

The tube argument of Section 2 there gives a graph $T=(A'/A)S+C_0+o(1)$ in a sector. Here $A$ is the direct horizontal coefficient, $A'$ the coefficient in the starting plane of the other list for the chosen sign. For opposites rotate physical space first, multiplying $f$ by a constant of modulus one. The moduli in (1) do not change under the rotation because the starting and final coordinate changes are unit scalings. Now $A'=A$. The direct and reflected graph proof uses only (2), holomorphy of all $X_i$ at $1/S=0$ for $i\ge1$, cancellation of retracings and (6) there for the field with canceled incident plane. That field is still nonzero by physical radiation and analytic continuation. In its equation the coefficient is $-(k^2/4)X_l'(S)$. If necessary work first away from the isolated critical points. In fact $X_l$ is nonconstant and has nonzero derivative for large finite $S$ on each fixed list, even if its first nonconstant term has order greater than one in $1/S$. Equations (12)–(14) there give $v_l=v_1$, so $l=1$ by (1). The derivative comparison (15) uses only $v_1\ne0$ and gives $C_0=0$. The exact final argument gives $T=S$.

For nonparallel directions write $\alpha_j=ik\bar d_j/2,\ \beta_j=ikd_j/2$. On the graph take a ray where both signed rates for the other direction are nonzero. Unless the complex slopes for the two directions agree, one can choose this ray with unequal real rates. One sign would then give a strictly larger positive exponential, a contradiction. The slopes are both one if the starting plane of $S$ is the horizontal plane, and otherwise $\beta_j/\alpha_j=d_j^2$, which are distinct. Thus the starting planes agree, $l$ is odd, and the graph has $T=S+C_0+o(1)$. Choose a smaller sector and signs where both horizontal rates are positive, using physical conjugation as needed. For each signed pair $\alpha,\beta$ the calculation in Section 6 of the reflection construction gives
$$
 e^{\alpha C_0+\beta(u_l-u_1)}=1,\qquad
      \alpha(T-S-C_0)=2\beta(v_1-v_l)/S+O(S^{-2}).                        \tag{3}
$$
Indeed the first reflected trace factor is $1+2\beta v_1/S+O(S^{-2})$, the later bounded transfers preserve it through that order, and the final large opposite argument contributes $-\beta v_l/S$ at that order. The direct plane has factor $1+\beta v_l/S+O(S^{-2})$. This uses just the first derivatives in (2) and the expansions on the fixed list. Comparing the two ratios gives $v_l=v_1$, hence $l=1$. The two independent real parts in (3) give $C_0=0$.

For completeness there is a way to conclude $T=S$ here without assuming the graph is meromorphic at infinity. For either signed wave the value at $T=S$ is at most $C e^{C\sqrt{|S|}}$ on every bounded interval of lifted angles. It vanishes on the paired boundary histories, and changing histories costs just this bound by the fixed-history estimate and the characteristic formula with one bounded argument. Take a smaller sector where the two positive rates differ by at least $\delta |S|$ for some $\delta>0$. For each sign, after dividing by $e^{\alpha S}$ the difference quotient between $T=S$ and the nearby zero is bounded above and away from zero, by the simple limiting equation and Cauchy's estimate. The larger rate therefore bounds $|T-S|$ by $C\exp(C\sqrt{|S|}-\max_j\Re(\alpha_j^{\rm signed} S))$. The other field evaluated at $T=S$ is then exponentially small. By (5) of the [half-turn proof](carrying-a-zero-graph-through-a-half-turn.md) it is identically zero there. The simple root gives $T=S$ on the graph.

With $l=1$, $T=S$ means that the first exterior inverse is the same in the two constructions. Thus in the original **parameter** variables $z,w$ the relation is $(z-c_i)(w-\bar c_i)=a_i^2$. This polynomial identity continues back to the real arc, a contradiction.

The rest of Sections 1, 3 and 4 of the fixed-end argument applies on $Y^o$. In detail, the compact-projection angle test applies by the same single growing contribution, giving inner projections. Over $p_z$ in the second variable every lift is reflected. The preceding exclusion gives both angular restrictions (6) of that argument for the opposite waves. In the nonparallel case it rules out the entire large-height transition, which also suffices. The distance and Poisson estimates are on the original parameter double. The logarithms of the physical end variables have the same heights up to bounded terms and supply the angle conjugates in those inequalities. The majorant argument yields a fixed pair of lifts sharing nonzero height measure. For a reflected partner the all-scale rotation contradicts the growing-direction exclusion. For a direct partner the oscillatory estimate there applies since the two direct scattered traces have the fixed-history square-root bounds with cost $C e^{Cn}$ for $n$ turns. This excludes an off-circle parameter arc.

For an unrestricted rival the exterior last-exit and boundary contact arguments now apply using $f$ on the original exterior and its regular collar. If a component is missed, start in its free collar and follow a path into the first reflected parameter tile to its puncture, avoiding zeros of $f'$ on the way. This is possible by discreteness, with a final inverted ray and at most a critical point at its limit. If the image path first reaches competitor material at an earlier point, the local inverse and physical continuation give the forbidden parameter arc in this tile. It contains no original circle. Otherwise the path stays in the competitor exterior. At the limit the physical field of the rival and its first derivatives are bounded, even if the limit is on its $C^2$ boundary. Both physical coordinate paths have finite length at the end by (2). Differentiating the characteristic formula and applying Gronwall as in Section 7 of the reflection construction gives bounded traces, impossible for a first reflection along a growing ray. We may choose the direction of this final ray in advance. Thus all components must be retained. This proves the theorem.

## 3. Explicit noncircular examples with four components

Here is a choice of disks in ordinary Cartesian coordinates. The triples give the two coordinates of the center and the radius:
$$
               (0,0,100),\quad (202,0,100),\quad
                    (101,175,100),\quad (101,58,15).                     \tag{4}
$$
They are pairwise disjoint. We construct a finite positive measure $\mu$ supported on the part of $\Lambda$ inside the first disk with
$$
                 \mu(B(z,r))\le C r^{1+1/1000}\qquad (0<r\le1).           \tag{5}
$$
Only deterministic bounds on the nested disks are used. We give the finite certificate in detail so no dimension estimate for a limit set needs to be assumed.

For a word $i_1\ldots i_n$ with adjacent letters distinct denote the disk $I_{i_1}\cdots I_{i_{n-1}}(K_{i_n})$ by $B_{i_1\ldots i_n}$. Use the 108 four-letter words as indices. Allow a transition from $w=ijkl$ to $u=jklm$ whenever $m\ne l$. Write $B_{jklm}$ as a disk with center $c$ and radius $r$. A lower bound for length scaling under the outer inversion on this disk is
$$
                         \frac{a_i^2}{(|c-c_i|+r)^2}.                    \tag{6}
$$
This applies to every pair of points in the disk by the exact distance formula for inversion. To compute the disk in (6), inverting a disk $(c,r)$ by $I_h$ gives center $c_h+\lambda(c-c_h)$ and radius $\lambda r$, with $\lambda=a_h^2/(|c-c_h|^2-r^2)$.

Form a nonnegative rational matrix $L$ supported on the allowed transitions. In (6) replace $|c-c_i|$ by $(1+\lfloor 10^8 |c-c_i|\rfloor)10^{-8}$, then round the resulting lower bound down to a multiple of $10^{-9}$. These are the entries $L_{wu}$. With $h=L^8\mathbf 1$ the [exact calculation](check_deformed_arrays.py) verifies by integer and rational arithmetic
$$
     10^{-4}\le L_{wu}<1\quad\text{on the 324 transitions},\qquad
                            Lh>(103/100)h .
$$
It uses squared distances and integer square roots for the indicated rounding. Since $(99/100)^{1000}<10^{-4}$, for $s=1+1/1000$ we have
$$
                       \sum_u L_{wu}^s h_u>h_w
$$
on every row, using powers of individual entries. For an allowed transition distribute mass in the proportions
$$
                  \frac{L_{wu}^s h_u}{\sum_v L_{wv}^s h_v}
                              \le L_{wu}^s h_u/h_w .
$$
Start with mass one on any four-letter disk starting with the first index. This defines a positive measure on the nested set: integration of continuous functions is obtained by summing their values at representative points with the successive masses. Uniform continuity and shrinking diameters give convergence independent of representatives. The mass of each descendant disk is at most a fixed constant times the product of its transition bounds raised to $s$, by telescoping the $h$ factors. By (6) its diameter is at least that same product before taking powers times the smallest four-letter diameter, which is positive. Thus the mass is at most a constant times diameter to the power $s$.

To pass to arbitrary balls, every child has diameter at least a fixed positive multiple of its parent's diameter. Indeed for any prefix map on the final disk the ratio of largest to smallest length factor is uniformly bounded. For a nontrivial prefix its pole is in the disk of the last index of the prefix, different from the final disk, by applying the inverse maps to infinity. The distance ratio to that pole on the final disk is bounded by separation and boundedness of the fixed disks. The fractional linear or conjugate fractional linear distance formula gives the assertion, starting with the finitely many child ratios in the original disks. Stop each list the first time its diameter is at most $r$. Disjointness of stopped disks and the lower bound on diameters show that only a bounded number can meet any ball of radius $r$, by comparing areas in the ball of radius $2r$. This proves (5), increasing the constant for the initial scales.

Define
$$
           f(z)=z+\epsilon\int\frac{d\mu(\xi)}{z-\xi}.                     \tag{7}
$$
For every sufficiently small nonzero complex $\epsilon$ this gives the asserted example. The integral is holomorphic off the support, is $1/z+O(1/z^2)$ near infinity, and is Hölder continuous of exponent $s-1$ on the plane. For the last assertion take two points at distance $d\le1/4$. The near part within $2d$ of either point costs $O(d^{s-1})$ for each kernel by dyadic summation of (5). On the rest bound the difference by a constant times $d$ divided by squared distance. Summing in doubling annuli up to radius one and using the finite mass beyond proves the same bound. Thus (1) and the regularity assumptions hold for small $\epsilon$ by Section 1.

In fact **none** of the four image curves is circular. The map is regular and univalent on the entire closed exterior of the first disk for small $\epsilon$, by approximation on a neighborhood of that exterior since the support stays strictly inside that disk. If its image boundary were circular the map between disk exteriors fixing infinity would be affine by the disk automorphism formula. This contradicts the nonzero $1/z$ coefficient. On each of the other three closed disks it is also regular and univalent by compact approximation. A circular image boundary would make it fractional linear there by the disk automorphism formula. Analytic continuation on the exterior of the first disk would again force it to be affine. This proves the assertion.

**What worked.** The quantity that must decrease along long lists is the variation of the physical map on the reflected parameter tiles. Hölder continuity supplies this decrease even without a meromorphic extension across their limit set. The four disks in (4) support nontrivial perturbations by (5)–(7). The finite check certifies (5)'s matrix inequalities, while the scattering comparisons are analytic.

**Scope.** The theorem requires the indicated continuation of a parametrization of the true exterior and the first derivative comparisons. Arbitrary smooth walls need not admit this description. The competitor remains unrestricted within the original admissible class.
