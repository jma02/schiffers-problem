# Finite prescribed illumination for an arbitrary obstacle of bounded capacity

Let \(n\ge2\) and let \({\rm Cap}\) denote the inhomogeneous \(H^1(\mathbb R^n)\) capacity. Fix any \(A<\infty\) and **any preassigned infinite sequence of distinct real incident directions**. There is a finite prefix length \(m\), chosen from \(n,A\) and the direction sequence alone, such that for every \(k>0\), every bounded admissible \(C^2\) sound-soft obstacle \(D\) satisfying
\[
                         {\rm Cap}(kD)\le A
\]
is uniquely determined among all admissible sound-soft obstacles by the full complex far fields of those \(m\) waves at this single frequency. Capacity is taken on the closed solid after dilation by \(k\). Translation leaves it unchanged. There is no diameter, location, topology, enclosure or component-count assumption on either object. Only the true object's capacity is bounded. A fixed prefix works for arbitrarily many widely separated components of bounded combined capacity, and for every obstacle covered by a fixed number of wavelength-sized balls by subadditivity. Its length is qualitative and can increase with the capacity budget.

Scale to \(k=1\). A fixed initial block of measured waves bounds the number of low-energy states that can fit inside the entire concealed region. Each further distinct wave supplies an independent state if a discrepancy exists. This proof does not need a ball containing the rival.

## Bounded outgoing combinations independent of the diameter

Use the globally supported charge \(\sigma_c=(-\Delta-1)U_c\in H^{-1}\) of the zero-extended physical total for incident field \(I_c=\sum c_l e^{i d_l\cdot x}\), so \(U_c=I_c+R^+\sigma_c\). Test on the closed space of all \(H^{-1}\) distributions supported in \(D\) with the Yukawa inner product. The total pairs to zero there by the Dirichlet condition. The outgoing resolvent has the split
\[
       R^+=Y+T+B,\qquad Y=(1-\Delta)^{-1},\qquad
       \|T\|_{H^{-1}\to H^1}\le1/3,
\]
with \(B\) convolution by a smooth kernel whose derivatives of each fixed order are bounded by \(C(1+|x|)^{-(n-1)/2}\). A short heat smoothing of \(R^+-Y\) gives this decomposition. For a cutoff \(\chi\) equal to one near \(D\) with \(\|\chi\|_{H^1}\le 2\sqrt A\) (enlarge a positive budget harmlessly if needed), the localized kernel \(\chi(x)B(x-y)\chi(y)\) has Hilbert tensor norm \(H^1_x\otimes H^1_y\) bounded by \(C_n A\) by the product rule, including the mixed first derivatives. This is the Hilbert–Schmidt bound on the compressed smooth form in the Yukawa Hilbert space. Hence it has at most \(h=h(n,A)\) right singular directions above \(1/3\). [Global resolvent split](../Schiffer_Ansh/scratchpad/capacity-all-dimensions.md)

In the first \(M=2h+1\) columns annihilate these charge coordinates by linear conditions on \(c\). If needed impose additional homogeneous conditions to choose a regular coefficient space of dimension exactly \(M-h\). For every unit coefficient vector in it, testing the physical form with \(\sigma_c\) gives
\[
 \tfrac13\|\sigma_c\|_{H^{-1}}^2\le |\langle\sigma_c,I_c\rangle|
 \le C_{n,M}\sqrt A\|\sigma_c\|_{H^{-1}} .
\]
The last step tests against \(\chi I_c\). Thus simultaneously for any orthonormal basis of the chosen coefficient space the vector of corresponding scattered fields is \(H+g\), with
\[
             \|H\|_{H^1(\mathbb R^n)}
                 +\|g\|_{W^{1,p}(\mathbb R^n)}\le C(n,A,M,p),
       \qquad p>2n/(n-1).                                      \tag{1}
\]
Indeed \(H=(Y+T)\sigma\) in each component. Writing \(u=Y\sigma\), the identity \(\sigma=\chi\sigma=\chi u+\nabla\chi\cdot\nabla u-\operatorname{div}(\chi\nabla u)\) gives an \(L^1\) function plus the divergence of an \(L^1\) vector with bounded norms. Convolution with the smooth kernel and its derivatives proves the claim for \(g=B\sigma\) by Young's inequality. The full scattered field is continuous across the true wall under zero extension of the total. The estimates need only the regular combinations, even if the individual physical fields are large.

## A cube with small error is nearly all visible or nearly all concealed

Let \(G\) be the unbounded component of the joint exterior for a true solid and a rival matching the first \(M\) columns, and let \(F=\mathbb R^n\setminus G\). This filled set is compact for each pair and the extended true totals all vanish on \(\partial G\). Use lattice cubes \(Q_z=z+(0,1)^n\), enlarged cubes \(V_z=z+(-1,2)^n\), and slightly larger boxes \(B_z=z+(-2,3)^n\).

For every fixed \(0<\eta<1/4\) there is \(\epsilon>0\), depending only on these parameters and the fixed first \(M\) directions, with the following property. If
\[
  \int_{B_z} (|H|^2+|\nabla H|^2+|g|^p+|\nabla g|^p)<\epsilon,
  \quad\text{then}\quad
       \min\{|V_z\cap F|,|V_z\setminus F|\}<\eta .                 \tag{2}
\]
Here and below volumes are absolute since the basic cubes have unit volume. To prove (2), translate a contrary sequence of boxes to one fixed box and send their local errors to zero. Extract convergent orthonormal coefficient bases and convergent translation phases for the \(M\) directions. The vector of regular incident combinations converges locally analytically to a vector of free plane-wave combinations. Its common zero set in the open box has real codimension at least two. Otherwise the complex common zeros contain a hypersurface germ, where the \(M\) distinct exponentials restrict to a span of dimension at most \(h\), since the limiting regular space has dimension \(M-h\) and the limiting phases are nonzero. On any complex hypersurface they have rank at least \(\lceil M/2\rceil=h+1\). Both an elementary Helmholtz proof and a sharper projection-rank theorem are available. [Elementary rank proof](plane-wave-restriction-rank.md) · [Sharp projection-rank theorem](exact-plane-wave-rank-on-hypersurfaces.md)

The complement of the limiting zero set is connected in the open box and has full measure. This follows by perturbing polygonal paths off a locally finite real analytic stratification of codimension at least two. On a relatively compact ball therein let \(2\delta>0\) be a lower bound for the norms of the varying incident vectors for sufficiently late terms. Put \(\zeta=1\) on \(F\) and \(\zeta=\min(1,|H+g|/\delta)\) on \(G\). This defines a local \(H^1\) function. At each joint boundary point the error cancels the entire incident vector, and its continuous representative exceeds \(\delta\) on a neighborhood. The formulas then agree there. The gradients tend to zero in \(L^2\) and \(\zeta-\mathbf1_F\to0\) in local \(L^2\), by the vanishing error energy and \(p>2\). Poincaré and subselection yield a constant binary limit on this ball. On a countable exhaustion by overlapping balls these constants agree by connectedness. The zero set has measure zero, so \(\mathbf1_F\) tends locally in measure to one constant throughout the interior of the box. Since \(\overline{V_z}\) corresponds to a compact inner box, this contradicts failure of (2).

## How much room the concealed set gives a unit-energy trial

The number of lattice indices where the smallness hypothesis of (2) fails is uniformly bounded by some \(B\), by (1) and finite overlap of the \(B_z\). Call these indices exceptional. Every other index is either full or empty to accuracy \(\eta\) on its enlarged cube. Adjacent nonexceptional indices have the same label, since the enlarged cubes overlap in at least one unit cube. The full indices are finite for each pair because \(F\) is compact. For each coordinate, every coordinate value occurring at a full index also occurs at an exceptional one. Indeed walk from that index in a different coordinate direction until first leaving the full indices; the next index must be exceptional. This uses \(n\ge2\). Hence the total number of full indices is at most \(B^n\).

Let \(\Omega\) be the union of the basic cubes at the exceptional and full indices; its volume is at most \(B+B^n\). Every other basic cube meets \(F\) in volume less than \(\eta\). For some \(s>2\) from the unit-cube Sobolev embedding and any \(f\in H^1(\mathbb R^n)\) supported in \(F\),
\[
     \|f\|_{L^2(\mathbb R^n\setminus\Omega)}^2
        \le C_n\eta^{1-2/s}\|f\|_{H^1}^2 .
\]
Choose \(\eta\) initially so the right side is at most \(1/4\) for \(\|f\|_2=1,\ \|\nabla f\|_2\le1\). Every such trial therefore has \(L^2\) norm at least \(\sqrt{3}/2\) on \(\Omega\). The Fourier cutoff \(P\) to \(|\xi|\le4\) changes its \(L^2\) norm there by at most \(1/4\). For any orthonormal family of \(J\) such trials, the Hilbert–Schmidt norm of the localized Fourier cutoff gives
\[
    J(\sqrt3/2-1/4)^2\le\|\mathbf1_\Omega P\|_{\rm HS}^2
            =(2\pi)^{-n}|B_4|\,|\Omega| .
\]
This bound is independent of the geometry or the diameter of either solid. The location of \(\Omega\) need not be known.

Choose a prefix longer than this bound and at least \(M\). Any distinct matching pair would create a bounded discrepancy in a physical exterior containing one independent complex Dirichlet eigenfunction at unit wavenumber for every measured direction. Orthonormalizing them in that eigenspace yields zero extensions supported in \(F\) with unit norm and gradient norm one. This violates the trial count. The construction of the discrepancy and independence for arbitrary disconnected admissible solids use only Rellich uniqueness, zero wall traces, and independence of distinct plane waves modulo outgoing fields. [Discrepancy and rank](finite-waves.md)

In particular a direction sequence can be fixed once and used for every capacity budget, with a different guaranteed prefix length as the budget changes. The precise obstruction to making this argument independent of the budget is already visible for two identical balls of increasing radius. Their filled set is the entire ball and admits arbitrarily many disjoint unit-norm trials of gradient norm at most one, by translating a single sufficiently wide smooth bump. A size-independent proof by this route would have to use further information specific to the physical discrepancy. [Supported-charge estimates in detail](bounded-capacity-finite-charge-compression.md)
