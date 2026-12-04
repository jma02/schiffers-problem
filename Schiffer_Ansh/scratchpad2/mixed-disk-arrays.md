# One-wave uniqueness for planar arrays of unequal disks and small clusters

Let \(j_{1,2}=7.015586\ldots\) be the second positive zero of \(J_1\). Fix \(0<K<j_{1,2}\) for the spectral proof below. Experiment 6 extends every statement to one common \(K_+>j_{1,2}\), including that upper endpoint. The following constants depend only on the chosen bound. Distances in the theorem are measured in the scaled coordinates \(y=kx\), where the wavenumber is one. Thus a physical site radius \(R_i\) is denoted by \(t_i=kR_i\), and center distances in the estimates equal \(k\) times the physical distances.

**Theorem.** There exist a fixed center clearance \(L<\infty\) and positive \(\epsilon_0,\delta,\eta\) as follows. Take any finite number of locations with centers \(c_i\), mutual distances at least \(L\), and arbitrary \(0<t_i\le K\). At each location choose one of the following true sound-soft solids \(T_i\).

* A single filled \(C^2\) Jordan domain within filled-set Hausdorff distance \(\delta t_i\) of the disk \(\overline B_{t_i}(c_i)\).
* Any nonempty finite disjoint union of filled \(C^2\) Jordan domains in \(\overline B_{t_i}(c_i)\), provided \(t_i\le\epsilon_0\).

For \(a_i=(1+\log^+(1/t_i))^{-1}\), assume
\[
       \max_i\sum_{j\ne i}\frac{a_j}{\sqrt{|c_i-c_j|}}<\eta .
       \tag{1}
\]
Then the union \(\bigcup_i T_i\) is determined by the full complex far field of **every single prescribed traveling plane wave**, among all admissible planar sound-soft competitors with connected exterior. The true and competing solids may have different component counts. All constants are independent of their counts, of the smallest \(t_i\), and of the incident direction. \(L\) can be fixed before choosing the final three small thresholds.

There is a stronger weight in (1). Set \(S=K+3\) and define
\[
 b_i=\inf\bigl\{\|\chi\|_{H^1(\mathbb R^2)}^2:
       \chi\in C_c^\infty(B_{2S}(c_i)),\
       \chi=1\ \text{on a neighborhood of }T_i\bigr\}.
       \tag{2}
\]
The same theorem holds with \(b_j\) in (1), with a potentially different \(\eta\). This is a relative Sobolev capacity of the actual material in a fixed local ball. Uniformly \(b_i\le C(K)a_i\). Using \(b_i\) permits small distant influence from a sparse cluster even when its outer radius overestimates the amount of material. The only data used are those of the incident direction under consideration.

## 1. A logarithmic small-site response without a geometric regularity constant

Use the exact exterior outgoing Dirichlet-to-Neumann map \(\Lambda\) on \(\partial B_{3S}\), after recentering a site at the origin. For all sufficiently small provisional bounds on \(\delta,\epsilon_0\), every site in the theorem has support in \(B_S\). The outgoing form at wavenumber one on \(B_{3S}\) is
\[
 A(v,z)=\int_{B_{3S}}(\nabla v\cdot\nabla\bar z-v\bar z)
                  -\langle\Lambda v,z\rangle_{\partial B_{3S}} .
\]
On the subspace \(V_T\) of \(H^1(B_{3S})\) vanishing on \(T\) in the Dirichlet sense, its inverse from \(V_T^*\) to \(V_T\) is uniformly bounded over the provisional family. Here and below a Dirichlet total field is zero extended through the material.

For this uniformity suppose no such provisional bounds and constant exist. Choose a sequence with shape and small-cluster thresholds tending to zero, and normalized solutions of unit \(H^1\) norm with forcing tending to zero in the varying dual norms. Extract \(t_i\to t\in[0,K]\). If \(t>0\), the selected sites must be single Jordan solids converging in filled Hausdorff distance to \(\overline B_t\). The known planar connected-solid annulus estimate gives weak and strong Mosco conditions for \(V_T\). If \(t=0\), all supports shrink inside balls whose radii tend to zero, regardless of topology. The limiting space is unrestricted \(H^1\), since one point has zero planar \(H^1\) capacity. One can approximate smooth functions vanishing near the shrinking sets by multiplying the desired smooth test by one minus a logarithmic cutoff. Thus in both cases the weak limit solves the homogeneous, outgoing exterior problem, and is zero by uniqueness. Compactness in volume \(L^2\), compactness of outer \(L^2\) traces and the Gårding inequality on the fixed reporting disk contradict the normalization. Each individual inverse exists by the same Fredholm estimate and outgoing uniqueness. No bound on the number of particles in a shrinking site enters. [Connected-solid Mosco proof and fixed-circle estimate](hausdorff-one-wave-near-disk.md)

Let \(h\) be any incoming Helmholtz solution on \(B_{4S}\), in the \(H^1\) norm. The isolated scattered part \(w\) is extended as \(-h\) inside \(T\), so \(w\in H^1(B_{3S})\), \(A(w,z)=0\) for \(z\in V_T\), and \(w\) continues as an outgoing field. Pick \(\chi\) admissible in (2) with squared norm at most \(2b_i\). The lift \(-\chi h\) has \(H^1\) norm at most \(C\sqrt{b_i}\|h\|_{H^1(B_{4S})}\), since interior elliptic estimates control \(h,\nabla h\) on \(B_{2S}\). The difference between \(w\) and this lift belongs to \(V_T\) and has form right-hand side equal to minus the form applied to the lift. Uniform inversion gives
\[
            \|w\|_{H^1(B_{3S})}\le C\sqrt{b_i}\|h\|_{H^1(B_{4S})}.
            \tag{3}
\]
Define \(f=(-\Delta-1)w\) on the whole plane using this extension. This distribution is supported on \(\partial T\), because \(h\) is Helmholtz in the local ball. For \(|x|\ge 4S\) the outgoing Green representation and support of \(f\) give
\[
        \partial_x^\alpha w(x)
        =\langle f,\chi(\cdot)\partial_x^\alpha G(x-\cdot)\rangle,
        \qquad G(z)=iH_0^{(1)}(|z|)/4 ,
\]
using the distribution pairing without conjugation. All derivatives of the kernel on the support of \(\chi\) are \(O_\alpha(|x|^{-1/2})\). Apply the weak definition of \(f\) in \(B_{3S}\) and (3). The test function has \(H^1\) norm at most \(C_\alpha\sqrt{b_i}|x|^{-1/2}\). Consequently
\[
        |\partial_x^\alpha w(x)|
           \le C_\alpha b_i |x|^{-1/2}\|h\|_{H^1(B_{4S})}.
           \tag{4}
\]
The incident field only needs to be defined on its source ball. Only the scattered difference is continued outside. [Hankel asymptotics](https://dlmf.nist.gov/10.17)

For small \(t_i\), the support lies in \(B_{2t_i}\). Take a radial cutoff equal to one through radius \(3t_i\) and affine in \(\log r\) down to zero at radius one. Its squared Dirichlet norm is \(2\pi/\log(1/(3t_i))\), and its squared \(L^2\) norm is \(O(t_i^2+\log^{-2}(1/t_i))\). Smoothing with an inner margin gives \(b_i\le C/\log(1/t_i)\). At larger \(t_i\) one fixed cutoff gives \(b_i\le C(K)\), proving the stated comparison. Conversely, for a disk of radius \(t\) the outgoing monopole of a traveling plane wave is \(-J_0(t)H_0^{(1)}(r)/H_0^{(1)}(t)\). Its coefficient has modulus asymptotic to \(\pi/(2|\log t|)\). An isolated disk therefore rules out a uniform \(o(1/|\log t|)\) radius-only bound on the remote response. [NIST small-argument formulas](https://dlmf.nist.gov/10.7)

**What worked.** The energy cost of screening a small site is of order \(\sqrt{b_i}\). Using the cutoff again in the Green identity turns this into the sharper remote weight \(b_i\). **What failed.** A bound from the solution energy alone spends only one cutoff and loses a square root, which matters when many tiny sites are present.

## 2. A single clearance and the influence of other locations

All constants in (3) and (4) can now be frozen at the provisional bounds. Work with the stronger \(b_i\) hypothesis, denoting its left side by \(q\). With center separations at least \(16S\), the map from an incoming solution on site \(j\)'s \(B_{4S}\) to its scattered wave restricted to site \(i\)'s \(B_{4S}\) has \(H^1\) operator norm at most \(C b_j/\sqrt{|c_i-c_j|}\). Take the maximum norm on the product of the regular incoming spaces. For \(Cq<1/2\), the equations
\[
 h_i=I|_{B_{4S}(c_i)}+\sum_{j\ne i}w_j[h_j]|_{B_{4S}(c_i)},
       \qquad I(y)=e^{id\cdot y},
\]
are invertible by geometric series. They yield \(\max_i\|h_i\|\le C'\), \(\max_i\|h_i-I\|\le C'q\). The total \(I+\sum_j w_j[h_j]\) is the physical array field by its wall conditions, radiation and uniqueness.

For \(x\) outside all closed radius-\(R\) site balls take a nearest center \(c_i\). Then \(|x-c_j|\ge |c_i-c_j|/2\) for \(j\ne i\), whereas \(|x-c_i|\ge R\). By (4),
\[
        |U(x)-I(x)|\le C''\bigl((\sup_j b_j)R^{-1/2}+\sqrt2\,q\bigr).
\]
The capacities have a uniform upper bound from the common cutoff. Choose \(R>8S+2\) so the first contribution is \(<1/4\), and now fix, for example, \(L=4(R+4S+2)\). Finally shrink the provisional upper bound on \(q\) so the second contribution is \(<1/4\). The complement of all closed radius-\(R\) balls is connected and lies in the unbounded complex nonzero component. For any selected \(i\) the sum of all *other* scattered fields, with any fixed number of derivatives, is \(O_{R,\alpha}(q)\) throughout \(B_{R+1}(c_i)\). Indeed the source distances there remain at least half their center distances. These statements hold also for small sites a bounded distance apart, using the same fixed \(L\).

**What worked.** The field feeding any site differs from its incident plane wave by \(O(q)\) in its local incoming norm. **What failed.** The upper radius \(\epsilon_0\) on each unstructured site alone does not bound the sum of all influences when the count is unbounded. The row condition controls that aggregate. On a growing grid even a fixed small positive source weight gives an unbounded absolute inverse-square-root row sum. This example addresses the absolute estimate and makes no assertion of nonuniqueness on a grid.

## 3. Compactness at a varying radius, including zero

With this particular \(L\) fixed, if no final \((\epsilon_0,\delta,\eta)\) worked, there would be failing arrays with all three thresholds tending to zero inside the provisional bounds. Thus \(q\to0\). Select any sequence of sites; translate to its centers and divide the fields by the center incidence phases \(e^{id\cdot c_i}\). Extract \(t_i\to t\in[0,K]\), \(d\to d_*\).

When \(t>0\), only the single Jordan type can occur along this subsequence, eventually. Its domains converge to \(\overline B_t\), and its local incoming solutions converge to \(I_*(y)=e^{id_*\cdot y}\). The zero-extended native fields converge strongly in local \(L^2\) near the selected site, with bounded \(H^1\), to the isolated soft-disk total. This is the same Mosco argument as in Experiment 1, now with the inhomogeneous outer forcing from the convergent incoming waves. When \(t=0\), both allowed types lie in shrinking balls. The same argument yields the free plane wave, also directly from (3) since \(b_i\to0\). On every compact subset of \(B_{R+1}(0)\setminus \overline B_t\) there is smooth convergence in the translated frame. For \(t=0\) use the punctured ball for this last assertion. Up through the reporting annulus the conclusion follows from interior regularity. Beyond it, use the convergence of the selected scattered field's Cauchy data on a fixed free reporting circle and Green representation, and the \(O_R(q)\) bound on contributions from all other sites. A fixed \(L\) suffices since the entire argument takes place inside this ball.

Suppose a bounded complex nonzero chamber of the actual array persists. It must be contained in a single radius-\(R\) ball by Experiment 2. Select its location as above. Restrict a nontrivial real quadrature of \(U\) to that chamber, extend by zero and normalize its \(L^2\) norm to one. These functions have squared Dirichlet norm one by the Helmholtz equation. They have zero Dirichlet boundary values in the energy sense: truncating each real positive and negative part away from zero gives approximants with compact support in the chamber, since the field vanishes everywhere on its boundary. Thus their translations have a strong \(L^2\) limit of unit norm after extraction.

For \(t>0\) the weak Mosco condition for this host makes the limit vanish inside \(B_t\). Its reference disk exterior has connected complex nonzero set at every positive radius and direction. Every nonzero point of \(B_R\setminus\overline B_t\) thus connects by a nonzero path to the sphere of radius \(R+1/2\), in the reference exterior. Truncate the path at its **first** crossing of that sphere. The resulting compact path fits inside the chart \(B_{R+1}\) and stays a positive distance from the disk. Uniform convergence shows it and a small initial neighborhood belong to the unbounded nonzero component of the actual array. Indeed its endpoint lies outside all radius-\(R\) balls by the fixed clearance. Hence the limiting chamber function vanishes on the reference exterior nonzero set. The zero set itself has area zero by analyticity. For \(t=0\), the punctured plane is connected and the limiting incident wave is nowhere zero, so the identical path argument makes the limit vanish outside the one point. Both cases contradict unit norm. It follows that the true field has no bounded nonzero chambers in any sufficiently late failing array. An equal-data soft rival must then be contained in the union of the true materials by exterior continuation along the nonzero paths. [Disk exterior connectedness](folded-wall-audit.md) · [Arbitrary-rival containment and chamber argument](multiple-folded-components.md)

If a rival differs, select one true connected component not retained. Within its site either this component has a touching equal-data rival, in which case the planar same-side contact lemma already forces retention, or the residual room inside it carries two independent Dirichlet quadratures of \(U_{\rm rival}\) at eigenvalue one. This includes complete omission, in which case the room is the entire true component. If the selected site's \(t_i\to0\), each of its components fits inside a ball of radius \(2t_i\): monotonicity and \(\lambda_1(B_{2t_i})=j_{0,1}^2/(4t_i^2)>1\) rule out such a room.

For \(t_i\to t>0\), write \(\lambda_s(B_t)\) for the interior Dirichlet eigenvalues. The certified disk frequency atlas gives either \(\lambda_3(B_t)>1\), or a scalar projection with \(2m\) strictly alternating cyclic conormal signs and \(\lambda_{m+2}(B_t)>1\). The atlas supplies strict spectral margins throughout \(0<t\le K<j_{1,2}\), including its interval endpoints. For this single folded host the exterior Riemann-map angle tests transfer every strict sign from the reference to the translated native conormal. The tests can be supported on a collar inside \(B_{3S}\), free of all other sites. They use precisely the strong zero-extended \(L^2\) convergence, uniform energy, smooth exterior convergence and kernel convergence obtained above. Strict lower spectral bounds survive by outer disk inclusion. On the other hand the shell quadrature's \(2m\) signs require at least \(m+1\) nodal domains, hence at least \(m\) strict lower eigenvalues and two at the operating energy. They require \(\lambda_{m+2}(\operatorname{int}T_i)\le1\), including complete omission. With no sign test, independence and the simple ground state already require \(\lambda_3\le1\). This contradicts the applicable strict margin and proves both stated versions. [Disk signs and spectral atlas](disk-frequency-atlas.md) · [Ordered pressure transfer](hausdorff-one-wave-near-disk.md) · [Componentwise retention proof](multiple-folded-components.md)

**What worked.** The zero-radius limit gives the free plane wave even for unboundedly many particles in a shrinking location. A positive subcritical radius has the isolated disk's conormal and an independently certified strict spectral margin. Truncating a reference path at the first crossing keeps every test within a fixed chart. **What failed.** The strict ninth-eigenvalue margin vanishes at \(j_{1,2}\). Experiment 6 uses nodal counts for a pair of physical modes there.

## 4. Arbitrary sparse sites of fixed outer radius

**Corollary.** In the capacity-weighted theorem, the second type of location can instead be any admissible collection in \(\overline B_K(c_i)\) with \(b_i\le\epsilon_{\rm cap}\), for some \(\epsilon_{\rm cap}(K)>0\). Its occupied diameter can approach \(2K\) even when its capacity tends to zero. Disk-like locations retain precisely the original hypotheses. This statement implies the shrinking-cluster option by the radial cutoff estimate.

Keep the same sequence proof but let \(\epsilon_{\rm cap}\to0\) with the two other small thresholds. For any selected sequence of the unstructured sites, cutoffs of squared \(H^1\) norm \(\le2b_i\) now tend strongly to zero. Multiplication of any smooth test by \(1-\chi_i\) gives a strong zero-on-material approximant. The weak limit is unrestricted, so uniform local inverse bounds remain valid. Equations (3) and (4) give strong \(L^2\) convergence of the local zero-extended native fields to the freely incident plane on \(B_{R+1}\), even if the material intersects every test path there.

For such a site take the **complex** normalized chamber mode \(e_j=\mathbf1_{C_j}U_j/s_j\), \(s_j=\|\mathbf1_{C_j}U_j\|_2\), after recentering and phase rotation. As above it has unit \(L^2\) norm and unit squared gradient norm. Extract a strong \(L^2\) limit \(e\) and \(s_j\to s\ge0\), using bounded local field norms. The identity \(e_j(s_j e_j-U_j)=0\) passes to the limit in \(L^1\). If \(s=0\), the limiting nonzero plane \(I_*\) gives \(eI_*=0\), which contradicts unit norm. If \(s>0\), then \(s e/I_*\in H^1(B_{R+1})\) takes only the values zero and one almost everywhere. A two-valued \(H^1\) function has zero gradient by the Sobolev chain rule and is constant on this ball. It is zero in the annulus \(R<|y|<R+1\), also a contradiction. After global containment, any omitted or partially replaced true component at such a site has area at most \(|T_i|\le b_i\), from the \(L^2\) term in (2). Faber–Krahn excludes its required Dirichlet mode. Folded disk sites use Experiment 3 unchanged. [John's normalized chamber quotient for perforated limits](https://github.com/jma02/schiffers-problem/blob/ae2b7a32bf965b0620078f0ad76d0a05936e0171/scratchpad/bulk-potentials-and-one-wave-uniqueness.md)

**What worked.** Capacity controls the local scattered energy, its remote amplitude and the amount of material that could contain a discrepancy. The quotient argument needs only strong volume convergence to the plane. **What failed.** A small capacity does not imply small occupied diameter for a disconnected site. The path-by-path proof for a shrinking site cannot simply be reused inside its fixed support ball.

## 5. Replacing cross-class rows by a fixed separation

Split the locations into two classes. Suppose each class separately satisfies the capacity-weighted row bound with threshold \(q_0\). Let \(D_{\rm cross}\) be the minimum center separation between the two nonempty classes and let \(B_*=\sup_i b_i\), uniformly bounded. For a center \(x\) in one class, choose its nearest center \(c_\ell\) in the opposite class. The sum of that opposite class at \(x\) is at most \(B_*D_{\rm cross}^{-1/2}+\sqrt2\,q_0\), since each other distance is at least half its distance to \(c_\ell\). The full row is at most
\[
             (1+\sqrt2)q_0+B_*D_{\rm cross}^{-1/2}.
\]
Thus it suffices to control only the two within-class rows and impose one fixed, sufficiently large cross-class spacing. The same argument works for radius weights. This alternative is useful when small clusters and disk-like sites have different distributions.

## 6. A common upper radius above the second dipole threshold

**Corollary.** There exists \(K_+>j_{1,2}\) such that the theorem and the sparse-site and cross-class variants above all hold throughout \(0<t_i\le K_+\), with one choice of constants independent of the array and incidence. Put \(t_*=j_{1,2}\). The partnered nodal theorem supplies a \(\gamma>0\) such that a connected Dirichlet chamber inside the unit disk with a two-plane of real modes, one member having eight or more nodal domains and every nonzero member having five or more, has wavenumber at least \(t_*+\gamma\). Its proof uses the Dirichlet form, interior eigenfunctions and nodal pieces, which apply to the present \(C^2\) chambers. One choice is
\[
 K_+=t_*+\tfrac12\min\{\gamma,\,7.01559-t_*\}.
\]
The bracket \(7.01558<t_*<7.01559\) makes the gain strictly positive. Its numerical size remains unknown. [Partnered nodal gap](disk-dipole-endpoint.md) · [Endpoint and sign audit](disk-dipole-endpoint-audit.md)

Use this fixed \(K_+\) in the reporting radii and clearance. Experiments 1–4 still give exterior containment and eliminate small-capacity and zero-radius discrepancies. A failing sequence would therefore have a non-retained disk-like site with limiting radius \(u\in(0,K_+]\). For \(u<t_*\) the previous spectral test applies. For \(t_*\le u\le K_+\) the disk atlas gives fourteen cyclic signs for one real projection, while the all-projections certificate gives at least twelve for **every** nonzero real projection. These strict signs transfer to the full array conormal on the selected wall by the same local conformal-angle tests. For the universal count, if some projections failed, normalize their physical coefficients to the unit circle and extract a limiting phase. Its twelve strict sign arcs transfer to the varying phases by convergence of the complex flux on each of the finitely many test bumps. [Fourteen-sign range](disk-frequency-atlas.md) · [All-projections range](endpoint-semicircles.md)

After the contact reduction the connected Dirichlet chamber is either the host interior with strictly buried rival components removed, or the **whole host interior** if the rival omits this component. In both cases the two real rival-field quadratures are independent by continuation to their traveling incidence and have the true outer conormal. The alternating-sign argument gives a member with at least eight nodal domains and at least seven for every nonzero real member. Renormalizing these members in chamber \(L^2\) preserves their nodal domains. Divide the translated chamber coordinates by \(s_n=(1+\delta_n)t_i\) along the failing sequence. The full host fits in \(\overline B_{s_n}\), so both chamber types now lie in the unit disk and have wavenumber \(s_n\to u\le K_+<t_*+\gamma\). This contradicts the partnered gap and proves the corollary, including total omission.

**What worked.** The scaled chamber comparison permits the full interior as well as a perforated interior. Consequently the same positive gain works for every array size and all site radii simultaneously. **What remains.** An explicit numerical value for the partnered gap would be needed to extract a numerical gain from this formula.

**Relation to existing array results.** The fixed-circle interaction system, nearest-center estimate and localized chamber contradiction also appear in the [separated bulk-effective array theorem](https://github.com/jma02/schiffers-problem/blob/ae2b7a32bf965b0620078f0ad76d0a05936e0171/scratchpad/separated-bulk-sound-soft-arrays.md). That theorem uses unweighted geometric rows for bounded effective bulk potentials, with a separate small-volume condition in its hard-ball limit. The earlier [separated small solids theorem in dimensions at least three](https://github.com/jma02/schiffers-problem/blob/9d89b8e/Schiffer_Ansh/scratchpad/soft-separated-small-solids.md) controls subwavelength configurations using their higher-dimensional small-size behavior. The planar additions here are the logarithmic source weight, the intrinsic capacity alternative, and a single array mixing arbitrary small clusters with folded Jordan disks out to \(kR_i\le K_+\). An exact disk at \(kR_i=K_+\) has ten interior Dirichlet eigenvalues strictly below the scattering energy by the atlas count. The [equal-radius array](multiple-folded-components.md) at \(kR=6.45\) is included.
