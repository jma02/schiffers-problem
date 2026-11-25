# A uniform lower bound on emitting material from a Laurent wall arc

Suppose a bounded planar \(C^2\) sound-soft obstacle \(D\) with connected exterior has an open regular boundary arc of
\[
     z=R(t),\qquad w=W(t)=R^\#(1/t),\qquad |t|=1 ,
\]
in characteristic coordinates \(z=x_1+i x_2,\ w=x_1-i x_2\). Here \(R\) is rational and \(R^\#(t)=\overline{R(\bar t)}\). The arc has a regular parametrization on a parameter interval free of poles. Assume there is a point of the parameter sphere at which **both** \(R\) and \(W\) have poles. Allow either of these cases:

* Their pole orders differ.
* They have the same order, and the moduli of the two leading coefficients in a common local parameter differ.

The second condition is independent of the local parameter. These hypotheses apply to any finite exterior Laurent chart \(R(t)=a_1t+a_0+\sum_{j=1}^{p}a_{-j}t^{-j}\), \(a_1a_{-p}\ne0\), with \(p\ge2\), and to every nondegenerate ellipse \(p=1,\ |a_1|\ne|a_{-1}|\). Other parts of the true boundary may be arbitrary.

For **every positive frequency and prescribed real traveling wave**, let \(B\) be a bounded \(C^2\) rival with connected exterior giving the same full complex far pattern. Write \(E\) for the union of its components whose individual physical conormal layers have nonzero outgoing far field. There is a positive lower bound depending only on the true obstacle and selected arc for \(\mathcal H^1_\infty(E)\), the one-dimensional Hausdorff content. The same holds for its logarithmic capacity. The result is uniform over location, size and number of rival components, as well as frequency and incidence. In fact, in any fixed ball containing the closed true obstacle in its interior, the material **inside that ball** has positive content and capacity lower bounds, with constants also depending on the ball.

## Growth at the simultaneous poles

Use a local coordinate \(v\) vanishing at the pole, and put \(z=R(t),\ w=W(t)\). Write \(z\sim A v^{-p},\ w\sim C v^{-q}\) with \(AC\ne0\). Identify a real unit incidence direction \(d\) with a complex number of modulus one, and put
\[
       P_d=(\bar d z+d w)/2,\qquad \rho=\sqrt{zw}.
\]
Fix a limiting direction \(d_0\). There is a small open interval of ray angles \(s=\arg v\) on which one of the two signed waves \(e^{\pm ikP_d}\) outgrows the continued physical scattered layer for every \(d\) sufficiently close to \(d_0\). When \(p\ne q\), choose the angular interval so the imaginary part of the higher-order term of \(P_{d_0}\) has modulus bounded below by a fixed positive fraction of its amplitude. On a closed subinterval this gives \(|\Im P_d|\ge c\max(|z|,|w|)\), while \(|\rho|=o(\max(|z|,|w|))\).

For \(p=q\), choose a branch of \(\rho\) in the angular sector. Its asymptotic phase is \(\arg\sqrt{AC}-p s\). The limit of \(P_{d_0}/\rho\) equals
\[
         \Lambda=(u+u^{-1})/2,\qquad u=\bar d_0 A/\sqrt{AC}.
\]
Since \(|u|\ne1\), one has \(\Lambda\notin[-1,1]\): the roots of \(u^2-2\lambda u+1=0\) have modulus one for \(-1\le\lambda\le1\). Choose an angle \(\theta\) with \(|\Im(e^{i\theta}\Lambda)|>|\Im e^{i\theta}|\), by strict real-linear separation of the point from the segment. The inequality holds with positive margin on a closed interval of accessible ray angles and for \(d\) near \(d_0\). Hence on these rays, eventually
\[
                 |\Im P_d|\ge|\Im\rho|+c|\rho|
\]
for some \(c>0\). In both cases the angular interval can be shortened so the winning sign is fixed.

Here the layer estimate is for each *individual* rival, with its own \(k>0\), source support, and determination. Remove all components with zero partial pattern first: their exterior layers are zero, so the others alone give the same data and physical Dirichlet traces on their own walls. On a real seed, the total and its complex conjugate are both zero. Their complexifications have the two signed incidences and the outgoing or incoming Hankel layer, respectively. Suppose that a path from this seed to the terminal ray avoids the reduced material in both physical projections \(z,\bar w\). Then both layer representations continue on it and both totals vanish along the graph by the one-variable identity theorem. On the ray, uniformly over the particular compact source boundary,
\[
      \sqrt{(z-y)(w-\bar y)}
          =\rho\big(1+O(|y|/|z|+|y|/|w|)\big)
          =\rho+o(|\rho|),
\]
with the root eventually chosen near \(\rho\). Continued Hankel kernels on a fixed sheet have size bounded by a polynomial in \(|\rho|\) times \(\exp(k|\Im\rho|+o(|\rho|))\). Indeed choose the terminal angle in the interval away from the finitely many asymptotic Hankel cut directions. The standard large-argument expansions for \(H_0^{(1)},H_0^{(2)}\), sign reversal of their argument and the integer logarithmic increments proportional to \(J_0\) give this bound on every reached determination. The sheet indices are bounded uniformly over that rival's source boundary: the finite path before the eventual sector stays clear of every source projection, and the remaining ray has bounded argument variation once both coordinates dominate the entire source support. Integrating against the physical density preserves the exponential bound. One signed incident exceeds it as \(v\to0\), contradicting the zero graph. The distances at which the eventual estimates hold may depend on the particular rival and frequency.

## Choosing an unblocked ray from a physical seed

If the global content lower bound failed, take a sequence \(E_j\) of vanishing content and a subsequence of incident directions converging to \(d_0\). In the preceding allowed angular interval choose a closed, nontrivial, sufficiently narrow subinterval. There is a single thin one-parameter family of parameter accesses, starting at nearby points of the given unit-circle arc and ending on the corresponding straight rays \(\arg v=s\) all the way to \(v=0\). Construct the compact part along a smooth embedded path from a regular seed to the middle terminal ray, avoiding the finitely many poles and critical points of both coordinate maps. Take a tubular strip about it, transverse to the seed arc at the start and agreeing with angular coordinates in the terminal annulus. The two endpoint label coordinates are smooth with nonzero derivative; relabel and narrow the strip as necessary. Its exceptional labels, where either projected path meets \(E_j\), have total length at most \(C\mathcal H^1_\infty(E_j)\) on the compact part: in finitely many smaller inverse charts of either coordinate the label is a Lipschitz function of the physical point.

The same bound holds on both infinite projected tails with constants fixed before \(j\). For a pole \(z\sim A v^{-p}\) the local inverse on a sufficiently narrow image sector is
\[
       v=\Phi\big((A/z)^{1/p}\big),\qquad \Phi(\xi)=\xi+O(\xi^2)
\]
with an analytic \(\Phi\) and a choice of root. Restrict the angle interval so that this sector and the corresponding \(w\)-sector each have width less than \(\pi/2\). Sufficiently far along the rays their images lie in outward half-planes avoiding zero; choose their boundary lines far enough out for the respective inverse germs to be valid throughout the entire half-plane. The inverse angular label extends there as a real branch of \(\arg\Phi((A/z)^{1/p})\). Its gradient is \(O(1/|z|)\) and the half-plane is convex, giving one Lipschitz constant on the whole tail. The same calculation for \(w\sim C v^{-q}\) and complex conjugation gives the second label bound. Compact leftover annuli are covered by the earlier inverse charts.

Independently take a family of physical seed accesses from infinity through the true exterior. Start with a smooth embedded arc meeting the true wall transversely at the middle seed; it can follow a straight ray outside a ball. Thicken its compact part to a strip ending on the same smoothly parametrized wall subarc, and use parallel rays on its unbounded part. The physical label is Lipschitz on each of finitely many compact charts and on the whole straight tail. Its blocked labels therefore cost at most \(C'\mathcal H^1_\infty(E_j)\). This is a separate physical access into the common unbounded exterior; the two complex-coordinate paths thereafter need only avoid the rival sources.

For large \(j\) there is a label surviving all three tests. Its physical access gives the common zero germ at the seed by Rellich and wall continuity, since the rival is absent there. The associated unbounded parameter access then contradicts the growth comparison. This proves the content bound without any Dirichlet spectral restriction.

## Localization

Choose a concentric annular buffer between the true obstacle and the boundary of any fixed ball containing it. If \(E\) misses a circle of radius \(r\) in this buffer, all of \(E\) is inside that circle. Indeed the rival components outside the circle are disjoint full Jordan solids separated from its closed disk. The exterior of the disk and these finitely many solids is connected. The true scattered field is regular near each of the outside solids and agrees with the sum of all rival layers on that exterior. Near an outside component \(K\), the true scattered field minus the layers of the other components is regular through \(K\) and agrees with its individual layer on an outer collar. It extends that layer to an entire outgoing wave, which must vanish. This contradicts membership of \(K\) in the reduced material.

Thus either the radial projection of \(E\) inside the fixed ball covers the full buffer interval, giving a content lower bound equal to its width by the 1-Lipschitz radius map, or the global bound just proved applies wholly inside the ball. A Frostman probability on a compact set of positive one-dimensional content \(h\) has \(\mu(B(x,r))\le C r/h\). Integration of the positive logarithmic kernel gives a uniform upper bound on its energy for \(h\) bounded below, hence a positive lower bound on capacity. One can take a closed, strictly smaller ball still containing the buffer if the stated outer ball is open. [Related winding proof for rational interior ovals](rational-interior-wall-source-balance.md)

A Hausdorff-convergent sequence of emitting compact sets also has a limit containing a connected component of positive diameter. Otherwise the compact limit \(E_*\) is zero-dimensional. Its two rational-coordinate preimages are compact and zero-dimensional, since a connected subset maps to a singleton with finite fiber. Their union with the finite coordinate poles is still zero-dimensional. After taking \(d_j\to d_0\), choose a terminal ray in a growth interval, starting far enough out that both coordinate images avoid a fixed ball containing all \(E_j\). A free point exists on the real seed subarc since \(E_*\) cannot contain a nondegenerate arc. Connect it to the chosen terminal point on the parameter sphere avoiding the two preimages and the poles; deleting a closed zero-dimensional set does not disconnect a connected surface. Likewise choose a compact physical seed access through the true exterior avoiding \(E_*\), and extend it outside the fixed ball. The two compact coordinate images and physical access retain clearance for large \(j\). The same unbounded terminal comparison is impossible.
