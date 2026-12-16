# Fifteen independent current determinants for two prescribed incident waves

Fix $k>0$, two distinct unit vectors $a,b$ and a nonempty bounded sound-soft obstacle $D$ of class $C^2$ with connected exterior $E_D$ in $\mathbb R^n$, $n\ge2$. The material can be disconnected. Let $U_a,U_b$ be the total fields and use the real column
$$
             f=(\Re U_a,\Im U_a,\Re U_b,\Im U_b)^T .
$$
Choose a two-dimensional linear plane containing $a,b$, with oriented orthonormal coordinates $x,y$. For opposite directions any such plane works. Use directional derivatives in these two directions, keeping the other coordinates fixed. Write
$$
     j_{ij}=f_i(\partial_x f_j,\partial_y f_j)
                      -f_j(\partial_x f_i,\partial_y f_i)
                    \qquad(1\le i<j\le4).
$$
These are the two selected components of six currents. List the six pairs of indices in lexicographic order. For distinct pairs $I<J$ put
$$
                        d_{IJ}=\det(j_I,j_J).
$$

**Theorem 1.** The fifteen real functions $d_{IJ}$ are linearly independent on every nonempty open part of $E_D$. In higher dimensions the open set here is open in $\mathbb R^n$. Opposite directions are included. There is no hypothesis that a competitor exists.

**Theorem 2.** In the plane suppose another admissible obstacle $D'$ gives both of the same complete complex patterns. Let $G$ be the unbounded common exterior. On every nonempty connected component $C$ of $E_D\setminus\overline G$,
$$
                    \int_C d_{IJ}\,dA=0\qquad(I<J).                 \tag{1}
$$
Consequently **every nonzero real linear combination of the fifteen determinants takes both signs in each such region**. The result holds with the two obstacles interchanged, using the corresponding fields. There is no restriction on the number of holes, wall intersections or common auxiliary components.

This is a test of an individual pair. For example, if the real Dirichlet eigenspace of $C$ at $k^2$ has dimension four, one can test independence with **any real eigenbasis in the region alone**. Indeed the four real fields belong to that space and are independent by the [disagreement region argument](two-prescribed-eigenspaces.md). A real invertible basis change induces an invertible change on the six currents by taking its second exterior power, hence also on their fifteen determinants. More generally the span made by forming currents of all basis pairs and then their determinants must have dimension at least fifteen. Section 4 below gives a test from the fields in a single exterior, using the actual repeated values of two stream functions.

## 1. An equivalent statement about four functions

Use the row $N$ given by
$$
                       N c=\det(f,f_x,f_y,c) .
$$
For a constant real four by four matrix $B$ put
$$
                       D_B=N B f .                                \tag{2}
$$
The functions $d_{IJ}$ are independent if and only if $D_B=0$ identically implies $B$ is scalar. Here is the linear algebra. For distinct $i,j,l$, the determinant of $j_{ij},j_{il}$, with reversed indices allowed by antisymmetry, is $f_i$ times the three-row minor in rows $i,j,l$ of $(f,f_x,f_y)$. This accounts up to signs for the twelve off-diagonal products $N_h f_i$, $h\ne i$. For disjoint indices
$$
                \det(j_{12},j_{34})=N_1f_1+N_2f_2,
$$
and permutations give the other two pair sums up to signs. These three sums span all four diagonal products modulo $\sum_i N_i f_i=0$. For instance the three coefficient vectors for sums with index one, together with the all-ones vector, form a basis. This proves the equivalence.

A relation (2) on an open set extends throughout $E_D$ by real analyticity. We can therefore test it arbitrarily far out in the selected plane. Scale lengths to $k=1$, and put $\sigma=(n-1)/2$. On that plane write $r$ for distance from the origin, $\theta$ for the unit position vector and $P(\theta)=(F_a(\theta),F_b(\theta))^T$ for the two outgoing far coefficients. We use
$$
 \binom{U_a}{U_b}
     =\binom{e^{ia\cdot X}}{e^{ib\cdot X}}
       +r^{-\sigma}e^{ir}\big(P(\theta)+O(r^{-1})\big).            \tag{3}
$$
Here $X$ is the spatial point. The expansion of the amplitude in parentheses is available to any fixed number of powers of $1/r$, with angular derivatives, and radial derivatives of the amplitude remainder gain an inverse power. This follows from the fixed-order outgoing kernel expansion in the exterior Green representation on an enclosing sphere, where source points have bounded distance from the origin. Equivalently one can use the finite radial expansion of each kernel before integrating. Only the first correction and differentiated remainder estimates will be needed.

We recall two details used in separating terms in (2).

* The matrix with rows $P(a)^T,P(b)^T$ is nonsingular by the [optical identity in Section 1 here](derivatives-of-the-four-real-total-fields.md). Thus neither entry of $P$ vanishes identically on the selected circle. Their ratio is nonconstant there. For any regular angular parameter $u$, $\det(P,P_u)$ is nonzero on a dense open subset. Otherwise a constant relation on an interval continues around the circle.
* In finite products of (3) and its derivatives a phase is $\exp(i(l r+\gamma\cdot X))$, with integer $l$ and $\gamma$ in the selected plane. After identical pairs $(l,\gamma)$ have been grouped, different pairs have different radial frequencies on a dense open set of rays of that plane. Along such a ray the first coefficients in a vanishing expansion must vanish separately by averaging against the opposite phases on long radial intervals. Subtract the terms already determined to be zero and repeat at each power, including half-integer powers. The resulting coefficient identities extend by continuity. In particular we can separate powers of $e^{ir}$ and the plane phases in the calculations below. This uses finite expansions to the order being tested.

## 2. Nonparallel directions

Use coordinates $\alpha=a\cdot X,\ \beta=b\cdot X$ in the plane. They are independent, hence we can use $f_\alpha,f_\beta$ in (2). In complex notation for each real pair the incident column is
$$
                             Z=(e^{i\alpha},e^{i\beta}).
$$
Identify $\mathbb C^2$ with $\mathbb R^4$ for this display and use the real bilinear form
$$
           Q(X,Y)=\Re(\bar X_1Y_1-\bar X_2Y_2).
$$
The leading part of (2) says $BZ$ is in the span of $Z,Z_\alpha,Z_\beta$ for all $\alpha,\beta$ by phase separation. These three vectors are independent and their span is the kernel of $Q(Z,\cdot)$. Thus $Q(Z,BZ)=0$ for every independent pair of unit complex numbers. A real quadratic form vanishing there is a multiple of $Q(X,X)$. Reversing one entry kills the mixed block, then each diagonal block is constant on its unit circle. Subtracting a scalar from $B$ we may assume it is skew with respect to $Q$. Its action has the form
$$
             B(u,v)=(i\lambda u+c v+d\bar v,\
                             i\mu v+\bar c u+d\bar u)
$$
for real $\lambda,\mu$ and complex $c,d$, by writing the mixed block as a real linear map and its transpose. Write
$$
\begin{aligned}
      BZ&=gZ+L Z_\alpha+M Z_\beta,\\
      h&=c e^{i(\beta-\alpha)},\qquad j=d e^{-i(\alpha+\beta)},\\
      g&=\Re(h+j),\qquad L=\lambda+\Im(h+j),\qquad
                                  M=\mu+\Im(-h+j).
\end{aligned}                                                       \tag{4}
$$

Consider the next coefficient in (2) at $r^{-\sigma} e^{ir}$. In the complexification of the real column the positive radial phase has entries $P$ in the two unbarred positions and zero in the two barred positions. Denote this column by $V$. Write $\theta=p a+q b$ for real $p,q$. Then $\partial_\alpha r=p,\ \partial_\beta r=q$. The linearization of (2) at the incident column is
$$
         Q\big(Z, B V-(g+i p L+i q M)V\big)=0 ,                    \tag{5}
$$
where the bilinear form is now extended complex linearly. Indeed subtract the first three columns times $g,L,M$ from the fourth before taking its first variation. In (5) we have divided by the nonzero factor relating the incident determinant to $Q(Z,\cdot)$. Phase separation first gives the full determinant identity for all independent $\alpha,\beta$ at fixed $\theta$, so this division is legitimate.

Use skewness and (4) to move $B$ to the first entry. Equation (5) becomes
$$
 [2g+i(p-1)L+iqM]F_a e^{-i\alpha}
          -[2g+ipL+i(q-1)M]F_b e^{-i\beta}=0 .                   \tag{6}
$$
The coefficients at $e^{i(\beta-2\alpha)}$ and $e^{-i(2\alpha+\beta)}$ are respectively
$$
           \tfrac12(1+p-q)c F_a,\qquad
           \tfrac12(1+p+q)d F_a .
$$
Neither affine factor vanishes on an open arc of the unit circle. Thus $c=d=0$. The coefficient at $e^{-i\alpha}$ now gives $(p-1)\lambda+q\mu=0$ identically, so $\lambda=\mu=0$. Only the subtracted scalar is possible.

## 3. Opposite directions

Take $a$ along the $x$ axis and use coordinates $x,r$ in the selected plane on either side of that axis. Put $\kappa=x/r$ with $-1<\kappa<1$. Derivatives in $x$ below are at fixed $r$, and derivatives in $r$ are at fixed $x$. The coordinate change is regular off the axis. Use an invertible complex change of the four rows with first two entries $\bar U_b,\bar U_a$ and last two entries $U_a-\bar U_b,U_b-\bar U_a$. Conjugate $B$ by this change. Now the column is the sum of three parts
$$
      f_0=(X,0),\qquad
      f_+=(0,H),\qquad
      f_-=r^{-\sigma}e^{-ir}(\text{bounded amplitudes}),\qquad
      X=(t,t^{-1})^T,\quad t=e^{ix},\qquad
      H=r^{-\sigma}e^{ir}\big(P+O(r^{-1})\big).
$$
The amplitudes have the expansions of Section 1. Write $X'=(it,-it^{-1})^T$ and
$$
                    B=\begin{pmatrix}B_{11}&B_{12}\\
                                      B_{21}&B_{22}\end{pmatrix}
$$
in two by two blocks. Apply (2) in the form $\det(f,f_x,f_r,Bf)=0$.

The coefficient at $r^{-\sigma}e^{ir}$ comes from $f_r$ alone supplying the wave, since $(f_0)_r=0$. Thus $\det(P,B_{21}X)=0$ for all $t$ and $\kappa$. The columns $P$ span $\mathbb C^2$ by (1) of the derivative tests and continuity to the two ends of the semicircle, giving $B_{21}=0$. At $r^{-2\sigma}e^{2ir}$ we next get $\det(P,B_{22}P)=0$. Indeed the leading two lower columns must be in positions three and four since the leading $x$ derivative of the outgoing part costs an extra inverse power. The directions of $P$ take infinitely many values, so $B_{22}$ is scalar. Subtract this scalar times the full identity. We now have
$$
                       Bf=(Y,0)^T
$$
in block notation.

To use the next order let $D=\det(P,P_\kappa)$, nonzero on a dense open set of $\kappa$. The positive phases give
$$
 \begin{aligned}
      \det(H_x,H_r)&=r^{-2\sigma-1}e^{2ir}(-iD+O(r^{-1})),\\
      \det(H,H_r)&=r^{-2\sigma-1}e^{2ir}(-\kappa D+O(r^{-1})).
 \end{aligned}                                                       \tag{7}
$$
Indeed $\partial_x\kappa=1/r$, $\partial_r\kappa=-\kappa/r$. In the second determinant subtract $(i-\sigma/r)H$ from $H_r$. This eliminates the unknown first correction in the undifferentiated amplitude at the required order.

The coefficient of $r^{-2\sigma-1}e^{2ir}$ is now
$$
 D\{-i\det(X,Y_0)+\kappa\det(X',Y_0)\}
     = iD\{(\kappa-1)t(Y_0)_2+(\kappa+1)t^{-1}(Y_0)_1\},            \tag{8}
$$
where $Y_0=B_{11}X$. In fact the two lower columns must be supplied by $H,H_r$ or $H_x,H_r$ when the other entries are incident. The signs in (8) are the two signs of the expansion along the upper rows. One must also check **four** scattered factors with net phase $2r$, especially for $n=2$. Every such product has size $O(r^{-4\sigma-1})$ because its $x$ derivative is taken at fixed $r$. This is smaller than the order in (8).

Taking the coefficients of $t^2,t^{-2}$ gives the vanishing of both off-diagonal entries of $B_{11}$. The constant term gives $(\kappa-1)(B_{11})_{22}+(\kappa+1)(B_{11})_{11}=0$ for every $\kappa$, so $B_{11}=0$. Finally take the coefficient of $r^{-3\sigma-1} e^{3ir}$. There must be three positive scattered factors and one incident factor. The last column now has no incident part and the third never had one. Since $f_+$ has only lower entries, the same expansion gives (8) with $Y_0$ replaced by $B_{12}P$. The coefficients at $t,t^{-1}$ give $B_{12}P=0$ on the dense open set. Thus $B_{12}=0$. This completes the proof of Theorem 1.

## 4. Repeated values in the plane

From now on $n=2$ and we allow the original $k>0$. Extend each current by zero in the material. It is continuous there, since the total fields vanish on the wall and their gradients are locally bounded up to it. In the fluid the divergence vanishes by the identical scalar Helmholtz equations. It vanishes distributionally on the whole plane by the zero boundary values. There is therefore a real $C^1$ stream function $S_I$, unique up to a constant, with
$$
                   \nabla S_I=J j_I,\qquad
                  J(u,v)=(-v,u).
$$
For example integrate the rotated vector after smoothing, fixing a base point, and pass to locally uniform limits of values and gradients. Use arbitrary additive constants throughout.

For clarity the chamber $C$ can have an irregular boundary. The fields of $D$ restricted to $C$ belong to $H^1_0(C)$ by the boundary and truncation argument cited after Theorem 2. The extension of $\mathbf 1_C j_{ij}$ by zero is divergence free distributionally. Indeed test the weak equations of $f_i,f_j$ on $C$ against $\phi f_j,\phi f_i$ and subtract, for an arbitrary smooth test function $\phi$ on the plane. This gives
$$
                        \int_C j_{ij}\cdot\nabla\phi=0 .
$$
The same identity holds for $C^1$ tests by approximation on the bounded chamber. Taking $\phi=S_{kl}$ proves (1), up to the irrelevant sign. By Theorem 1 each nonzero combination is nontrivial on $C$, proving the sign statement.

For any independent real coefficient vectors $u,v\in\mathbb R^6$ put
$$
       S=(S_u,S_v)=\left(\sum_I u_I S_I,\sum_I v_I S_I\right),
       \qquad d=\det DS=\sum_{I<J}(u_Iv_J-u_Jv_I)d_{IJ}.
$$
By Theorem 1 the function $d$ is real analytic and nontrivial in $E_D$. For **every** smooth compactly supported scalar function $\eta$ on the reading plane,
$$
                           \int_C \eta(S(x))d(x)\,dA(x)=0 .         \tag{9}
$$
Indeed let $h(s,t)=\int_0^t\eta(s,r)\,dr$ and use the last divergence identity for $j_u$ with $\phi=h(S_u,S_v)$. The term involving the first derivative of $h$ vanishes pointwise, giving (9).

**Consequences for values.** Almost every point of $C$ has another point of $C$ with exactly the same two stream values and the opposite sign of $d$. In fact over almost every value the positive and negative counts in $C$ agree. To see this cover the regular points by countably many inverse patches and use change of variables on a disjoint measurable subdivision. The two counts are locally integrable since $C$ is bounded and $d$ bounded on its closure. Equation (9) gives equality almost everywhere. Null sets of values pull back to null sets among regular points by the same patches. The critical points in the fluid have area zero by analyticity and nontriviality.

There is a third point in the unbounded common exterior for an important class of these maps. With the two pairs $12,34$ referring to the two waves in the stated order, assume
$$
         b\ne\pm a,\qquad
               u_{12}v_{34}-u_{34}v_{12}\ne0.                      \tag{10}
$$
Then $S$ is a proper map of the whole plane, asymptotic up to $o(|x|)$ to the invertible linear map $M$ with rows
$$
            k J(u_{12}a+u_{34}b),\qquad
            k J(v_{12}a+v_{34}b) .
$$
Indeed the same-wave currents have incident parts $k a,k b$ and errors $O(|x|^{-1/2})$. The four mixed incident currents have only nonzero frequencies $\pm k(a\pm b)$. Their rotated versions have bounded trigonometric primitives, since they are curl free and each coefficient is parallel to its frequency. The errors in the gradients integrate along rays to $O(1+\sqrt{|x|})$, uniformly in direction. Put $\delta=\operatorname{sign}\det M$.

For almost every value the global number of positive preimages minus negative preimages equals $\delta$. One way to justify the count is to integrate $\eta(S)d$ over a disk large enough for the homotopy $(1-t)S+tM$ to miss the support of $\eta$ on its boundary for every $t$. The integral equals that of $\eta(Mx)\det M$ by Stokes' formula for the pullback of the closed two-form $\eta\,ds\wedge dt$ on the reading plane, approximating the $C^1$ homotopy smoothly if necessary. The latter integral is $\delta\int\eta$. Change variables on regular patches as above. Singular points make no contribution to either integral.

On the material the determinant vanishes. On the boundary of $G$ inside $E_D$ the fields of $D$ vanish by equality on $G$ and the boundary condition of $D'$, so the determinant vanishes there too. The remaining part outside $G$ is a countable union of chambers as above, each contributing zero by (9). The integrals add absolutely on the preimage of each compact set since the map is proper. Consequently the signed count on $G$ itself is $\delta$ almost everywhere. Thus for almost every point in $C$ its two stream values occur at **at least three distinct fluid points**, with both signs represented in $C$ and a point of sign $\delta$ in $G$.

## 5. A one-sided test using just the true fields

For a nonparallel pair take $S=(S_{12},S_{34})$. In this case even $DS\to M$ at infinity. With $\delta=\operatorname{sign}\det M$ the closed set
$$
          K_-=\{x\in\mathbb R^2:\delta\det DS(x)\le0\}
$$
is compact. Define the bounded closed set
$$
                           B=S^{-1}(S(K_-)).
$$
Then for **every** admissible joint competitor $D'$,
$$
                   E_D\setminus\overline G\ \subseteq B .          \tag{11}
$$
Indeed almost every point of every chamber has a reading attained at a point of the negative relative sign by (9). Continuity and closedness give (11) on the whole open set. No part of the construction of $B$ uses the competitor. If desired use additional choices of $u,v$ satisfying (10) and intersect the corresponding necessary sets wherever they are bounded, or use their closures. The choice above suffices for compactness.

If every connected component of the open set $E_D\cap\operatorname{int}B$ has area at most $4\pi j_{0,1}^2/k^2$, no competitor can protrude outside $D$, by the [four nodal domains bound](four-nodal-domains.md). For a protruding competitor there would be an open material difference in $E_D$ and thus at least one nonempty chamber there. This gives full uniqueness whenever proper contained competitors have also been excluded, for example if no component of the reference boundary is analytic all the way around, by [same-side contact](../scratchpad/cusp.md) and analyticity of a regular planar zero wall in the fluid.

## 6. A bounded example testing the limitation

The interior cancellation and independence requirements can hold simultaneously. Take the square $(0,\pi)^2$ and the four functions $\sin(mx)\sin(ny)$ with
$$
                 (m,n)=(1,8),(8,1),(4,7),(7,4).
$$
They are Dirichlet eigenfunctions for $k^2=65$. All fifteen determinants are independent. Here is a reproducible exact certificate. Write $X=e^{ix},Y=e^{iy}$. Replace each function by $(X^m-X^{-m})(Y^n-Y^{-n})$, dropping a common nonzero factor, and differentiate by $X\partial_X,Y\partial_Y$, also dropping common factors. Form the currents and determinants as before. Evaluate these fifteen integer Laurent polynomials, in the stated order, at $(X,Y)=(l,l^2+1)$ for the integers $l=2,\ldots,16$. The evaluation matrix with points as rows has determinant **948 modulo 1009**, by the integer calculation in the script. All denominators used here are invertible modulo 1009. Thus the determinant over the rationals is nonzero, proving independence, since a relation on the open square would hold as a Laurent polynomial identity.

For $S=(S_{12},S_{34})$ the two members of each function pair have opposite parity under $x\mapsto\pi-x$. The corresponding stream is even under this reflection, since its $x$ derivative is odd. Thus the two readings agree and the Jacobian changes sign at reflected points. The square is only an interior model. It supplies neither exterior traveling waves nor admissible scattering obstacles.

**What worked.** The two phases at infinity constrain all fifteen determinants, even though the incident parts of opposite waves depend on only one coordinate. Zero boundary data give a separate divergence identity in each region of disagreement. Together they force signed cancellations for every projection of the six streams.

**What remains.** These cancellations require neither a changing sequence of directions nor a prior on the competitor. A single chamber could still have the required folds. For a competitor strictly inside $D$ there may be no chamber in $E_D$, so (11) alone gives no test of that case. The global third point uses nonparallel directions.

[Finite calculations](check_current_determinants.py) verify the fifteen coefficients, the two phase calculations and the signed integral in an explicit bounded region. They do not test the existence of an obstacle pair.
