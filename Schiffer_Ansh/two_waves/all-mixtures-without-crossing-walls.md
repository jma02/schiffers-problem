# Finiteness over all mixtures, with no bound on the number of components

Fix a sound-soft obstacle $D$, two distinct unit incident directions $d_1,d_2$ (possibly opposite) and $k>0$ in dimension $n\ge2$. The obstacles are nonempty bounded $C^2$ open solids with connected exterior. Write $P=e^{ik d_1\cdot x}$ and $Q=e^{ik d_2\cdot x}$. Let $\mathcal H$ be a family of competitors. Between any two material components in this family require one of the following.

* They coincide.
* Their closures are disjoint.
* The closure of one lies inside the other.

This condition compares competitors with each other. The reference $D$ itself is arbitrary. A competitor can have any finite number of components, with no uniform bound.

**Theorem.** There are only finitely many $H\in\mathcal H$ for which

$$
       F_H(P+zQ)=F_D(P+zQ) \quad\text{for some }z\in\mathbb C,
\tag{1}
$$

where $F$ denotes the full complex far-field pattern. Consequently, for all but finitely many relative amplitudes and phases $z$, agreement at $P+zQ$ within $\mathcal H$ is equivalent to agreement at both $P$ and $Q$ separately. In particular only finitely many equal-strength phases can give additional matches.

The [preceding proof](mixtures-without-crossing-walls.md) reduces an infinite family to weights on one circle or straight line. This is precisely where its local argument with four weights stops. Here we show that a boundary integral vanishes separately around each maximal component in an infinite family. It is important to prove this, since Green's formula at infinity gives only the sum.

## 1. A real parameter and an oriented boundary integral

Suppose there are infinitely many competitors satisfying (1). The [finite list at each weight](one-equal-amplitude-measurement.md) and result 3 of the [preceding proof](mixtures-without-crossing-walls.md) give a sequence of distinct competitors with distinct weights on one circle or line. Indeed, joint matches are finite and any remaining match has a unique weight. Omit one point of the circle if necessary and write the incident fields, after multiplication by nonzero constants, as

$$
                           I_0+t_i I_1,\qquad t_i\in\mathbb R.
$$

For the circle $z=c+r(1+it)/(1-it)$ multiply by $1-it$ to get $(1-it)(P+cQ)+r(1+it)Q$. For a line use its affine parametrization. In both cases $I_0,I_1$ are linearly independent. Pass to a strictly monotone subsequence and change the sign of $I_1$ and of the parameters if needed, so $t_1<t_2<\cdots$. Write $u_i$ for the corresponding total field of $H_i$, extended by zero on the material.

We use three facts from the preceding proof.

* The exterior of every finite union of the closed competitors is connected. Thus the fields there have the form $u_i=a+t_i b$, by (1) and continuation from infinity. On any such exterior the two functions $a,b$ are determined by any two indices of the comparison.
* There is no infinite strictly increasing chain of material components among these competitors, by the polygonal path argument in Section 2 there.
* There is a common enclosing ball. For $v_0=(2\pi)^n/(2|B_{\sqrt2 k}|)$ any nonzero $H^1(\mathbb R^n)$ function supported on a set of volume less than $v_0$ satisfies $\int (|\nabla w|^2-k^2|w|^2)>0$ by the Fourier estimate (2) there.

Take a component $W$ of a member of the sequence. Whenever at least two members have no component strictly containing $W$, their fields determine $a,b$ on a collar just outside $\partial W$. Any other two such members give the same functions on a possibly thinner collar, by using the finite union of the comparisons. No uniform collar over the sequence is assumed. The fields have exterior traces and normal derivatives by the smooth boundary condition. With $\nu$ pointing out of $W$, set

$$
    p(W)=\Re\int_{\partial W}
            \left(\partial_\nu b\,\bar a-\partial_\nu a\,\bar b\right).
\tag{2}
$$

If two members own $W$ as a component, both $a,b$ vanish on the wall, so $p(W)=0$. For any owner $i$, $a+t_i b=0$ on the wall and

$$
               p(W)=-\Re\int_{\partial W}\partial_\nu u_i\,\bar b .
\tag{3}
$$

These formulas only use the exterior collar of the indicated component.

**Additivity.** In any infinite subfamily the maximal components are finite in number. Every component is contained in a maximal one since infinite strict increase is impossible. Maximal components have disjoint closures. All except finitely many would miss the first two members of this subfamily entirely, since those two have finitely many components. For any missed maximal component, the two fields interpolate the field of its owner throughout the component, with zero trace on the boundary. This solution is nonzero by continuation to infinity in the first two exteriors. So the component has volume at least $v_0$, and only finitely many fit in the enclosing ball.

The sum of (2) over these maximal components is zero. Indeed, use two members on the complement of the maximal components to define $a,b$. Green's formula gives the same integral on a large sphere, where it vanishes because the two fields there come from the same reference $D$ with zero boundary data. This uses derivatives pointing out of the solids in (2).

Also, if $W$ is maximal and has a unique owner, discard that owner. Then

$$
          p(W)=\sum_{V}p(V)
\tag{4}
$$

over the remaining maximal components inside $W$. They are maximal in the remaining family, so there are finitely many. Define $a,b$ from two remaining members and use Green's formula in $W$ outside these closed components. The functions now extend across $\partial W$ and agree there with those in (2). The sum is zero if there are no such components.

## 2. The sign of the integral

For a component $W$ owned by $i$ and any index $j$ with no component containing or equal to $W$, put

$$
    v_j=\frac{u_j}{t_j-t_i}\quad\text{in }W,\qquad
    E_j=\int_W (|\nabla v_j|^2-k^2|v_j|^2).
$$

The normalization depends on the chosen owner of the current $W$. All these $v_j$ have trace $b$ on $\partial W$, since $u_i=0$ there. They are smooth across this wall. Green's formula in their respective fluids gives

$$
  E_j=\Re\int_{\partial W}\partial_\nu b\,\bar b
                      -\frac{p(W)}{t_j-t_i}.
\tag{5}
$$

Indeed $\partial_\nu v_j=\partial_\nu b+\partial_\nu u_i/(t_j-t_i)$ on the outer side and (3) applies. The interior material contributes zero because $v_j$ vanishes there.

First suppose $|W|<v_0$ and $H_j$ misses $W$ entirely. For another member $H_l$ with no component containing or equal to $W$, the difference $v_l-v_j$ has zero outer trace. Since $v_j$ solves Helmholtz throughout $W$,

$$
   E_l-E_j=\int_W\big(|\nabla(v_l-v_j)|^2-k^2|v_l-v_j|^2\big)\ge0.
\tag{6}
$$

It is strictly positive if $H_l$ has material inside $W$, because $v_j$ cannot vanish on that open set. We record both consequences of the signs in (5).

* If $j<i<l$ and $p(W)>0$, then (5) would give $E_l-E_j<0$. Hence every such later $H_l$ must have a component strictly containing $W$. Equality of components would give a second owner and zero integral.
* If $j<l<i$ and $H_l$ has a component strictly inside $W$, then $p(W)>0$. Indeed $1/(t_l-t_i)-1/(t_j-t_i)<0$ in this order, and (6) is strict.

Next let $i<j<h$ and suppose $H_j,H_h$ have only proper local solids in $W$, possibly empty. Write

$$
       \delta=\frac1{t_j-t_i}-\frac1{t_h-t_i}>0,\qquad w=v_j-v_h.
$$

Let $\mathcal T$ consist of the components $S$ of $H_h$ inside $W$ that either have closure disjoint from $\overline{H_j}$ or **strictly contain** one or more components of $H_j$. Then

$$
   -\delta\,p(W)=E_j-E_h
        =\int_W(|\nabla w|^2-k^2|w|^2)-2\delta\sum_{S\in\mathcal T}p(S).
\tag{7}
$$

To see this, expand $v_j=v_h+w$ and integrate the mixed term using the equation for $v_h$. The outer boundary contributes zero since $w$ has zero trace. On any wall of $H_h$ contained in the closed material of $H_j$ both traces are zero. At any other wall $\partial S$ in $W$, use $u_j,u_h$ to define the local functions in (2), denoting the second by $b_S$. Then

$$
          w=\frac{t_j-t_h}{t_j-t_i} b_S,\qquad
      \Re\int_{\partial S}\partial_\nu v_h\,\bar w
           =-\frac{t_j-t_h}{(t_j-t_i)(t_h-t_i)}p(S)=\delta p(S).
$$

The fluid normal on that wall is opposite to $\nu$, giving the minus sign in (7). The zero extensions are in $H^1$, so integration against $w$ requires no differentiability of $w$ across the other walls.

## 3. A positive integral forces an impossible sequence of components

We show that every maximal component of every infinite subfamily has $p=0$. As the integrals sum to zero, it suffices to rule out a positive one.

If some maximal component has positive integral, it has a unique owner. Remove that member. By (4) some maximal component of the remaining family strictly inside the first one has positive integral. Repeat. This gives a strictly decreasing sequence of components with positive integral and distinct owners. Pass to a subsequence with the owners' indices strictly increasing, possible since they are distinct positive integers. Denote these components by $W_i$ with $i$ now ranging over the selected indices. They contain the common measurable set

$$
                             L=\bigcap_i W_i.
$$

Fix $i$ so late that $|W_i\setminus L|<v_0$ and put $W=W_i$. Each later selected $H_j$ contains $L$ because it has $W_j$ as a component. In particular for any two later members the difference $w$ in (7) vanishes on $L$, and its zero extension outside $W$ is in $H^1$. The integral on the right of (7) is nonnegative by the volume bound. Here and below one may use the measure of the set where the function is nonzero, as is clear from the Fourier proof.

Fix one such $j$. For each later selected $h$, consider the components of $H_h$ in $W$ which contain at least one component of $H_j$ there, allowing equality. Associate to each the nonempty set of components of $H_j$ it contains. There are finitely many possibilities for this collection of subsets since $H_j$ is fixed. Pass to an infinite subsequence of $h$ on which the collection is constant. For each subset that occurs, the corresponding components at different indices are comparable because they contain a common material component. Pass further so that, for each of the finitely many subsets, these components are constant or decreasing as $h$ increases. This uses the finite-color selection in Section 3 of the [preceding proof](mixtures-without-crossing-walls.md), and the impossibility of infinite strict increase. In particular, any component of a later member containing an old component of $H_j$ is contained in or equal to the component with the same subset at the earlier index of this subsequence.

For each $h$ in the subsequence, (7) with $p(W)>0$ forces a component $S\in\mathcal T$ with $p(S)>0$. It is disjoint from $W_j$ since $W_h$ lies strictly inside $W_j$, and $S$ is a different component of $H_h$. Thus $|S|<v_0$. Fix $h,S$ and take any later index $l$ in the subsequence.

**Case 1. The component $S$ contains material of $H_j$.** The component $S_l$ corresponding to that same subset of components of $H_j$ satisfies $S_l\subseteq S$. Equality would give two owners and $p(S)=0$. Therefore $H_l$ has only proper local material inside $S$, and it contains all of $H_j\cap S$. Normalize the energies in (5) on $S$ using its owner $h$ in place of $i$. Since $j<h<l$ and $p(S)>0$, (5) gives $E_l<E_j$.

On the other hand the calculation of (6) applies with the same inequality $E_l\ge E_j$. Indeed $v_l-v_j$ has zero trace on $\partial S$ and vanishes on all of $H_j\cap S$. Test the equation for $v_j$ in the fluid of $H_j$ with this difference. This eliminates the mixed term, and the volume bound gives the inequality. This is a contradiction.

**Case 2. The component $S$ misses $H_j$.** By the first consequence of (6) on $S$, the member $H_l$ must have a component $V_l$ strictly containing $S$. It lies inside $W$ and is disjoint from $W_j$. Indeed $H_l$ already has its component $W_l$ strictly inside $W_j$, so a different component covering $S$ cannot contain $W_j$ or $W$. Moreover $V_l$ misses $H_j$ entirely. If it met $H_j$, it would have to contain a component of $H_j$, since it contains $S$ which misses $H_j$. The subset comparison would put $V_l$ inside a component of $H_h$ containing that same old material. This is impossible because that component of $H_h$ would then contain $S$, a distinct component of $H_h$.

Now $|V_l|<v_0$, the earlier $H_j$ misses it, and $H_h$ has the proper component $S$ inside it. The second consequence of (6), with indices $j<h<l$ and owner $l$, gives $p(V_l)>0$. Hence every still later member must have a component strictly containing $V_l$, by the first consequence of (6). It is the unique component covering $S$. Applying this argument for every $l$ gives an infinite strictly increasing chain of components, a contradiction.

Both cases are impossible. Thus all maximal components have zero integral in every infinite subfamily, as asserted.

## 4. Finishing the proof

We give the link to the local test from the preceding proof, since here the coefficients are real in the parameter $t$ even though the fields are complex.

Let $W$ be maximal in any infinite subfamily, and let three of its local solids be ordered as $K_a\subseteq K_b\subseteq K_c=W$, with $K_a\ne W$. Choose a small enlargement $U$ of $W$ by a collar missing the other components of these three members. Since $p(W)=0$, the form

$$
                (v,w)\longmapsto\Re\int_{\partial U}\partial_\nu v\,\bar w
$$

is symmetric on the real span of the three fields. In fact its antisymmetric part on $b,a$ from Section 1 is exactly (2), by Green's formula in the collar. On this real span the boundary form equals the real volume form $\Re\int_U(\nabla v\cdot\nabla\bar w-k^2v\bar w)$, by integrating first with the member having less material and then using symmetry.

Use a real linear relation among $(1,t_a),(1,t_b),(1,t_c)$, with every coefficient nonzero. The same combination of the three fields vanishes on the collar and is supported inside $\overline W\setminus K_a$. Its volume form is zero. The combination is nonzero on an open set. If $K_a\ne K_b$, only the first field contributes in the open material difference. If $K_a=K_b\ne W$, the first two fields continue analytically through $\partial W$, and on the outside their combination is a nonzero multiple of the third field. Thus the volume bound gives $|W\setminus K_a|\ge v_0$.

This is the local test needed in [Section 5 of the preceding proof](mixtures-without-crossing-walls.md). For completeness, the deduction is as follows.

* If all members of an infinite subfamily contain a common measurable part $L$ of a maximal component $W$ with $|W\setminus L|<v_0$, all must own $W$. Otherwise there is exactly one full owner and all remaining local solids in $W$ are pairwise incomparable, by the test. Fix a proper member and discard the full owner. Every remaining member must meet every new maximal component inside $W$, by the test there with an empty local solid, a full one and a third member. Indeed the common part inside each such component is its intersection with $L$. There are at least two new maximal components, since a sole one would have an owner containing all the others locally. The fixed member cannot own them all. Choose one in which it is proper and repeat the argument there. At each repetition the same fixed member has strictly fewer components in the chosen region, which is impossible.
* An infinite strictly decreasing chain is therefore impossible. Take its owners and the intersection of the chain as the common part. In a sufficiently late tail the volume deficit in the first component is less than $v_0$, contradicting strict decrease.
* The maximal components are finite by Section 1. Each component has only finitely many maximal strict subcomponents from the family. Indeed, restrict to the members having no component containing or equal to it. If this subfamily is infinite, use the same finiteness of maximal components there. If it is finite, it supplies only finitely many components. Every strict subcomponent lies below a maximal proper one, by the absence of infinite increase. Infinitely many distinct components would now give an infinite strict decrease by repeatedly choosing one with infinitely many descendants.

Thus only finitely many obstacles can be formed. This contradicts the initial choice of infinitely many distinct competitors and proves the theorem. $\square$

The [arithmetic checks](check_mixture_flux.py) verify the two parameter orderings and the signs of the boundary terms using exact complex data represented by rational pairs.

**What worked.** The local boundary integral need not vanish simply because its sum is zero. A positive value, however, passes to a smaller component by additivity. Once little volume is changing, (7) forces another positive value on a separate component. Ordering the real parameters forces either incompatible energy inequalities or an endless sequence of growing components.

**What remains.** The component condition is used to continue the fields on the whole common exterior, to sum the boundary terms over whole walls, and in both cases in Section 3. The argument does not handle crossing walls. A competitor matching both original directions would match every mixture and is not ruled out by finiteness.
