# Two prescribed directions for an arbitrary finite number of planar disks

**Theorem.** For each $n\ge2$ there is an explicit countable list of nonzero real polynomials with rational coefficients in the center coordinates and squared radii of $n$ disks, with the following property. Suppose the closed disks are disjoint and none of the polynomials vanish. For **every** $k>0$ and **every** pair of prescribed nonparallel incident directions, their union is determined by its two full complex far fields against **every** admissible planar sound-soft competitor.

The list depends only on $n$. In particular a deterministic sufficient condition is algebraic independence over $\mathbb Q$ of the $3n$ coordinates consisting of the center coordinates and squared radii. The theorem concerns the true disk array. A competitor need not have circular or analytic boundary.

There is a stronger density statement. Fix **any** array of disjoint disks, with completely arbitrary centers and radii, including equal radii. For $t$ exterior to the disks put

$$
                          M_t(z)=\frac1{z-t}.
$$

The image array under $M_t$ satisfies the sufficient conditions outside a countable union of proper real algebraic sets of the **two real coordinates of $t$**. Thus the array can be approximated by identifying arrays even within this restricted family followed by similarities. The approximation is simultaneous for all $k$ and pairs of nonparallel directions. We do not use any invariance of the scattering equation under inversion.

The [two-disk proof](two-disks-against-arbitrary-competitors.md) covers *every* pair of disks. For more disks the two reflected paths may start together and then separate. The proof below shows why the additional equations from these paths really do restrict the parameters.

## 1. The list of equations

Write $c_i=x_i+\mathrm i y_i$ for the centers and $s_i>0$ for the squared radii. Use independent coordinates $z,w$ agreeing with $x+iy,x-iy$ on the physical plane. Reflection in circle $i$ gives the two mutually inverse maps

$$
       f_i(z)=\bar c_i+\frac{s_i}{z-c_i},
       \qquad f_i^*(w)=c_i+\frac{s_i}{w-\bar c_i}.
 \tag{1}
$$

Use a nonempty list $P$ of disk indices without adjacent repetitions. We list the maps in order of application, alternating the two types in (1) and starting in the $z$ coordinate. Write $X_P$ for this composition and

$$
               X_P(T)=u_P+v_P/T+O(T^{-2}).
$$

For the list of just $i$ these numbers are $\bar c_i,s_i$. To append $i$ with next map $x\mapsto e+s_i/(x-\bar e)$ use

$$
      u_{Pi}=e+\frac{s_i}{u_P-\bar e},\qquad
      v_{Pi}=-\frac{s_i v_P}{(u_P-\bar e)^2}.
 \tag{2}
$$

These are rational expressions in the real parameters with coefficients in $\mathbb Q(i)$. The denominators are nonzero for disjoint disks. The point $u_P$ lies inside the disk of the last index in the appropriate coordinate, so $0<|v_{Pi}|<|v_P|$. Starting instead in the $w$ coordinate simply conjugates all entries.

First exclude $s_i-s_j=0$ for $i\ne j$. Next take every pair of lists $P,Q$ with the **same first index**, of **opposite length parity**, other than the case where one is obtained from the other by appending a single index. In the tree of lists take the path from the longest common prefix to $P$, then a single edge from $P$ to $Q$, and then the reverse path from $Q$ to the common prefix. Empty initial or final paths are allowed. This is a simple cycle of even length at least four. Set

$$
    \mathcal A(P,Q)=\sum_{(I,J)\text{ in the oriented cycle}}
                           (v_I u_J-v_J u_I).
 \tag{3}
$$

Exclude $\mathcal A(P,Q)=0$. Concretely, clear the denominators in (2)–(3) by products of nonzero factors and take the sum of squares of the real and imaginary parts of the numerator. This specifies the real polynomial for each pair. We prove in Section 3 that these polynomials are nonzero, even after restriction to the inversion family in the theorem in the sense of rational substitution and clearing denominators.

## 2. Why any ambiguity satisfies one of the equations

We give the reduction to the [two-disk argument](two-disks-against-arbitrary-competitors.md) in detail. The growth estimates there require a finite surface with a puncture that never represents the original tile. It is unnecessary for the reflected tiles themselves to be arranged in a chain.

Form the reflected domain $X$ from the exterior of the $n$ disks, continuing through all successive circles, with infinity and all its reflected images omitted. The tiles are indexed by reduced lists, with the empty list for the original tile. Disjointness and the contraction estimate in (2) give local finiteness of the seams, as in the [array construction](../scratchpad/disk-array-schottky.md). More precisely each physical inversion contracts every different closed disk by a factor bounded by a fixed number less than one. The tiles form a tree. In the reflected coordinate planes all maps are holomorphic as in (1).

Divide the disk indices into two nonempty groups. Label a tile by the pair of parities of the numbers of letters from each group. Its neighbors across the unfolded circles in a given group change the corresponding bit. Form a surface out of four copies of the original exterior, indexed by the two bits, gluing each circle to the corresponding circle in the copy with the indicated bit toggled. Use the conjugate coordinate on the copies of odd total parity. This gives a connected surface with four punctures, compact after filling them, and $X$ covers it by the tile charts. The copy with bits $(1,1)$ never represents the original tile. The conjugate covering works the same way.

Consequently Section 1 of the two-disk proof applies with this surface, selecting the puncture of $(1,1)$. To recall the argument, normalize a component of the joint complex zero curve from any real common zero arc and use a universal disk parameter. Its two coordinate projections go to the universal disks of the four-copy surfaces. On each surface solve $\Delta_{\rm hyp} h=1$ with local term $-\log\log(1/|\zeta|)$ at each puncture in a cusp coordinate, adding $(\operatorname{area}/2\pi)\log(1/|\zeta|)$ only at the selected one. The smooth correction on the filled surface exists by the zero total integral condition. Upon lifting, $h-\log(1/(1-|v|^2))$ is harmonic. At least one projected radius limit is on the unit circle almost everywhere, by local properness of normalization. Thus the sum of the mean heights diverges. The same horoball estimate bounds the logarithm of the prefix lengths and seam counts by a harmonic function plus a constant times the logarithm of one plus the sum of the two hyperbolic distances. The proof uses only finitely many compact seam collars and disjoint puncture neighborhoods. Comparing means gives points where at least one coordinate is in the selected end and the larger unfolded radius dominates every fixed power of the prefix lengths and crossing counts, as in (6) of that proof.

Sections 2–3 there now apply. Use the same real exterior base in both coordinate planes. A reflected remaining path loses one crossing. A pair of reversed crossings cancels exactly in the transfers on the final ray, since the two outside coordinate functions and anchors agree. On any reduced list the bound on the derivative of its $j$-th coordinate is $C\rho^{j-1}/|T|^2$ with a uniform $\rho<1$ by the physical circle contraction. Thus all error estimates hold with constants uniform in the lists. In particular, if the unfolded incident term is $e^{A T+B y}$, $AB=-k^2/4$, the leading term of the trace for a nonempty list is

$$
                  (-1)^{|P|} e^{A T+B u_{P_1}}
$$

on a growing sector, where $P_i$ denotes the prefix of length $i$. The calculation uses the actual center in the final coordinate of the first step, precisely $u_{P_1}$, which can now be complex. For the empty list the original incident term survives exactly up to the smaller scattered term. At least one actual coordinate at the chosen pair is bounded by the selection of the puncture.

For the sign and direction maximizing real growth, both contributions must grow comparably at a zero. The scalar Rouché argument in Section 3 of the cited proof continues the common curve to a graph at infinity in the two unfolded coordinates. Comparing the second nonparallel illumination forces both lists to start in the same coordinate, with opposite length parities. Conjugating the formulas if necessary, write the actual pair as $X_P(T), X_Q(S)$ with

$$
                     S=T+C+O(1/T)
$$

on a sector. A sign of each incident exponential grows on a smaller sector. The two values of $B/A$ are different.

For clarity, the coefficient comparisons in Section 4 of the two-disk proof use algebraic products in the two independent coordinates. No reality of the coefficients $u_I,v_I$ is needed for the terminal integral (17) or the trace difference (15) there. If one list is empty, the term at order $1/T$ gives $v_Q=v_{Q_1}$ for the nonempty list, which by (2) forces a single reflection. The two leading phase identities then force $C=0$. If neither is empty, that same order gives $v_{P_1}=v_{Q_1}$, so equal first squared radii. With the first exclusions in Section 1 of this note, the first index is identical. The leading phase identities therefore give $e^{A C}=1$ for the two independent real forms $\Re(A C)$, forcing $C=0$, and $S=T+O(T^{-2})$.

Now (15) of the two-disk proof gives the change of the normalized logarithm across an edge $I\to J$ of either list,

$$
                   -B(v_I u_J-v_J u_I)/T^2+O(T^{-3}).
$$

The same first trace is used for both. Contributions on their common path cancel, and evaluation at the actual pair adds the edge $P\to Q$. Thus

$$
            A(S-T)=-B\,\mathcal A(P,Q)/T^2+O(T^{-3}).
$$

The two ratios $B/A$ force (3) to vanish. For the arrays in the theorem this leaves only an adjacent pair, including the one-step case from the original end.

Section 6 of the cited proof then gives the exact circle identity. Indeed along $S=T$ the adjacent pair is on one original circle equation by (1), with zero on a suitable determination and only subexponential errors on any other fixed determination. The unique simple scalar root near $T$ therefore differs from $T$ by an exponentially small quantity in every sector of strict growth. Both signed waves permit continuation of the same root over an angular interval wider than $\pi$. The half-plane logarithmic integral forces $S=T$ identically. The polynomial circle relation continues to the original arc. This proves that every physical common zero arc on a reached determination lies on an original disk circle. The last-exit argument and the first reflected tile comparison there use only the connectedness of that open tile and the singular trace at its puncture, valid for any finite number of disks. They give equality against any admissible competitor.

## 3. Why no cycle equation is an identity

Fix an arbitrary disjoint array. For $t$ outside the disks its image under $M_t$ consists of disks with centers and squared radii

$$
        c_i(t)=\frac{\bar c_i-\bar t}{|c_i-t|^2-s_i},\qquad
        s_i(t)=\frac{s_i}{(|c_i-t|^2-s_i)^2}.
 \tag{4}
$$

Two functions $s_i(t),s_j(t)$ for distinct disks cannot agree identically. Their positive square roots at infinity would first give equal original radii, and then comparison of the two squared distances would give equal centers.

Now fix one of the cycles (3). The rational maps $X_I$ for distinct vertices of the same parity are different. Indeed their values at infinity lie in the interiors of different tiles with the punctures restored, using conjugation back to the physical plane for odd length. Also no nonempty word is the identity since it sends infinity to a finite point.

We vary $t$ and calculate (3) for the image array. The maps (1) conjugate by $M_t$ in the $z$ coordinate and by $M_{\bar t}$ in the $w$ coordinate. This follows either from (4) or from the circle identity and holomorphic continuation. For an input $T$ in the new $z$ coordinate the old input is $t+1/T$. Thus the new endpoint is

$$
      X_I^{(t)}(T)=\frac{1}{X_I(t+1/T)-t_I},
         \qquad
         t_I=
           \begin{cases} t & |I|\text{ even},\\ \bar t & |I|\text{ odd} .
           \end{cases}
$$

The new coefficients are therefore

$$
        u_I^{(t)}=\frac1{X_I(t)-t_I},
        \qquad v_I^{(t)}=\frac{-X_I'(t)}{(X_I(t)-t_I)^2}.
 \tag{5}
$$

Suppose the complex expression (3) vanished identically on an open set of real inversion parameters. It would then vanish as a rational function with $t$ and $\bar t$ replaced by **independent** complex variables $t,q$. Indeed after clearing denominators the change $t=x+iy,\ q=x-iy$ is an invertible complex linear substitution, and a polynomial in $x,y$ vanishing on a real open set is zero.

Choose $t$ so that all finitely many $X_I(t)$ are finite, the even values differ from $t$, and values within each parity are distinct. Only finitely many points are excluded. Choose any odd vertex $J$ of the cycle, and denote its predecessor and successor by $I,K$. They are distinct even vertices since the cycle is simple of length at least four. At $q=X_J(t)$ the term $v_J^{(t)}$ has a double pole, $u_J^{(t)}$ a simple pole and every other vertex is regular. The coefficient of the double pole in (3) is

$$
      -X_J'(t)\left(\frac1{X_K(t)-t}-\frac1{X_I(t)-t}\right)\ne0 .
 \tag{6}
$$

The derivative is nonzero because $X_J$ is fractional linear. This contradiction proves that the cycle expression is a nonzero rational function of the real inversion parameters. Its real squared numerator is then a nonzero polynomial after clearing denominators. In particular the polynomial in the full array variables cannot be an identity either.

This explains why the one-edge case must be removed before using the pole argument. There the predecessor and successor would coincide and the double pole would cancel.

## 4. Density and the scope of the result

For each fixed array there are only countably many pairs of finite lists. On the exterior parameter set their exceptional loci are closed with empty interior by Section 3. The Baire category theorem gives a dense intersection of their complements. One can also choose the real and imaginary parts of $t$ algebraically independent over the field generated by the original real data. No distribution of $t$ or of the obstacle parameters is involved.

Choose such $t$ tending to infinity and follow the inversion by the similarity giving

$$
        -t^2\left(M_t(z)+1/t\right)=\frac{z}{1-z/t}.
$$

These maps tend to the identity with every fixed number of derivatives near the original compact array. Translation, rotation and scaling preserve the assertion of identification for all $k$ and all nonparallel pairs, by transforming the incident waves and far fields. Thus identifying arrays with the same number of disks approach the original array in center and radius coordinates and in every fixed boundary $C^m$ norm.

**What worked.** The two separate inversion parameters in the polynomial identity expose one double pole whose coefficient cannot cancel. This works even when all original centers lie on a line or all radii agree. The [exact checks](check_disk_cycle_exceptions.py) test the transformed coefficients, cycle orientation and pole coefficients for finite lists.

**Limit.** An array on an excluded locus may still be unique. These equations are necessary for the remaining possibilities in the comparison, and no sufficiency for constructing a competitor is asserted. In particular approximating a fixed excluded array by identifying arrays does not transfer uniqueness of the measurements to the limit. The argument still uses a circular true obstacle class and nonparallel directions.
