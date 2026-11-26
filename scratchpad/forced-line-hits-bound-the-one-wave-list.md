# Unknown wall positions on measured line segments bound the full one-wave list

Fix one prescribed traveling plane wave, its wavenumber \(k>0\), and its exact complex far field. All candidates are compact nonempty \(C^2\) sound-soft solids with connected exterior in dimension \(n\ge2\). Write \(L\) for the number of matching candidates. An inclusion-minimal candidate has at least \(\lceil\log_2 L\rceil\) bounded nonzero chambers of its own total field. Each chamber \(C\) supplies a strictly lower real ground state and two independent real Dirichlet eigenfunctions at \(k^2\), all in \(H^1_0(C)\). These triples on distinct chambers have disjoint supports. [One candidate carries every split on a path](one-candidate-carries-a-finite-list-path.md)

## A compulsory hit with unknown location

Choose a bounded open reporting region \(\Omega\) containing all bounded chambers, and a finite family of straight cylinders \(P_j=Y_j\times(0,l_j)\subset\Omega\). The second coordinate increases along the unit vector \(e_j\). A cylinder may run all the way to the reporting boundary. Suppose the data certify that **every** candidate meets almost every segment over \(y\in Y_j\) at some coordinate \(s\in[a_j(y),b_j(y)]\subset[0,l_j]\). The bounds are measurable and the material point can depend on both \(y\) and the candidate. For each of the two caps declare whether every bounded-chamber test vanishes there. Sufficient conditions for this declaration are a cap on the reporting boundary, or a cap in the closure of the common unbounded nonzero chamber. A cap merely known to be fluid for one candidate need not have this property.

Put \(c_{j,-}=1\) when the lower cap has this zero condition and \(c_{j,-}=2\) otherwise. Define \(c_{j,+}\) in the same way for the upper cap. Set
\[
 H_j(y)=\max\{c_{j,-} b_j(y),\ c_{j,+}(l_j-a_j(y))\},\qquad
 V_j(y)=\pi^2/H_j(y)^2 .
\]
The lower segment, from 0 to the material hit, has Dirichlet data at the hit. Its cap contributes a second Dirichlet condition when declared, and is free otherwise. Its first one-dimensional energy is at least \(\pi^2/(c_{j,-}s)^2\). The upper segment gives \(\pi^2/(c_{j,+}(l_j-s))^2\). Empty segments can be omitted. Hence for every finite linear combination \(v\) of the chamber tests of **one** candidate,
\[
 \int_{P_j}|\partial_{e_j}v|^2\ \ge\ \int_{P_j} V_j(y)|v|^2.               \tag{1}
\]
First use finite sums of compactly supported smooth approximants in the individual chambers, extended by zero. They vanish at every material point, including a tangential contact, and on each declared cap. Apply the interval inequality and integrate in \(y\). Convergence in \(H^1\) proves (1) for the actual modes. This avoids taking point values of a Sobolev representative along exceptional lines.

For constants \(\theta_j\ge0\) such that
\[
 A(x)=I-\sum_j\theta_j{\bf1}_{P_j}(x)e_j\otimes e_j\ \ge\ \epsilon I
\]
for some \(\epsilon>0\), take the Dirichlet operator
\[
 B_\theta=-\nabla\!\cdot A\nabla+
                  \sum_j\theta_j{\bf1}_{P_j} V_j .
\]
Its form on \(H^1_0(\Omega)\) is closed and has compact resolvent. Indeed \(H_j\ge l_j/2\), so the potential is bounded. Equation (1) makes its energy on the whole chamber test space at most the ordinary Dirichlet energy. Min–max on the carrier of a longest comparison path gives
\[
       3\lceil\log_2 L\rceil\ \le\ N_{B_\theta}^{\le}(k^2).              \tag{2}
\]
Taking the smallest count over several choices includes the ordinary enclosure count at \(\theta=0\). For a local reporting region, the same proof bounds the number of whole chambers of any one candidate in that region. Low modes on a known open subset of the common unbounded nonzero chamber can also be adjoined if their supports miss the cylinders, or if their smooth approximants satisfy the same declared cap conditions. These modes miss all candidate material and are supported separately from the chamber triples. Their ordinary Dirichlet count at or below \(k^2\) then subtracts from the right side of (2).

For example, use \(k=1\), \(\Omega=(0,3\pi/2)\times(0,5\pi)\), and suppose the data force a hit in the middle third of every segment parallel to the first axis. Both ends are Dirichlet. The ordinary box has at least three modes below one, with energies \(4/9+j^2/25\) for \(j=1,2,3\). The longest subinterval allowed after a hit has length \(\pi\). The box comparison with weight \(\theta=19/20\) has first energy
\[
 (1-\theta)4/9+\theta+1/25>1 .
\]
Thus no chamber fits. The hit position can vary independently on different segments in this comparison. This is a comparison of spectral tests for stipulated data certificates. No scattering datum realizing this particular box certificate is supplied.

## Certifying the intersections from the same column

Recover the exterior germ from the exact far field. One sufficient straight-segment test starts with known physical germs at both ends, for instance at caps in the accessible exterior. Continue the first germ along the entire segment. If the terminal germ differs from the known physical germ there, each matching candidate meets the segment. Otherwise its physical solution would provide that same continuation throughout. At the first material hit, the incoming continued field is zero by continuity and the soft trace. Thus an enclosure of all possible incoming zeros on the segment provides \([a_j,b_j]\). A different value or a different derivative at the terminal end certifies a germ mismatch. The argument also works if continuation from a known end has a certified nonremovable singularity at an interior point. In that case include the singular point itself as a possible first hit. A numerical failure to continue has no such implication.

Zero-free initial intervals in this test already belong to the common unbounded nonzero chamber whenever the initial germ starts there. In applying (2) those intervals can already be removed from the chamber enclosure. A compulsory hit known only at the end of such a removed interval gives no further universal spectral gain there.

There is a second certificate on closed curves that can lie entirely inside the hidden region. Suppose every reachable germ that could represent a physical continuation at the start of a closed curve either fails to continue around it or returns as a different germ. Any matching candidate must meet the curve. Indeed, if the curve were contained in its connected fluid, a physical access path and one traverse of the curve would supply a returning germ. Testing just one sheet is sufficient only when it is the only possible incoming sheet, or when the obstruction holds on the other possible sheets as well.

In a planar annulus foliated by these circles, use polar coordinates about its center. Cutting a periodic circle at an unspecified material hit gives an interval of length \(2\pi r\) with two Dirichlet ends. Consequently every chamber test satisfies
\[
      \int_{P}r^{-2}|\partial_\phi v|^2\,dx
             \ \ge\ \int_{P}\frac{|v|^2}{4r^2}\,dx .                     \tag{3}
\]
This can be inserted in the same comparison form, with the unit angular direction in place of \(e_j\). Take an annulus with positive inner radius for a bounded potential. The constant \(1/4\) is sharp for the circle inequality with one unknown zero.

An actual example of this interior certificate is the physical column of any noncircular planar ellipse. The signed confocal parametrization gives two analytic sheets over the plane with its two foci removed. A simple loop enclosing just one focus exchanges the sheets. The lifted total is bounded near each focus, since its analytic parametrization extends on the compact real parameter neighborhoods over that focus. The two germs never agree as germs over a base point. Agreement would propagate on the connected double cover, descend the total to a single-valued bounded Helmholtz field near the punctures, and make both singularities removable. The resulting entire scattered field is outgoing and hence zero, contradicting the soft trace of the traveling incident wave on the ellipse. A physical access path in any rival exterior can avoid the two isolated foci, so the two sheets exhaust the possible incoming germs. Every rival therefore intersects every circle enclosing just one focus. An entire annulus of such circles can lie strictly inside the true ellipse, without a certified common exterior point on any of its circles. Formula (3) gives interior information on this measured column independently of the existing full ellipse uniqueness theorem. [Signed focal cover and analytic expansion, Experiment 2](../Schiffer_Ansh/scratchpad/soft-confocal-ellipsoid-all-k.md)

Earlier directional tests bound the spectrum from the cross sections of a known outer enclosure. Tests with prescribed perforated guards impose Dirichlet conditions on a known part of each guard. Here an entire family of candidates can respect a compulsory cut at varying, unreported positions on the same segments or circles. [Directional enclosure tests](../Schiffer_Ansh/scratchpad/soft-directional-spectral-rooms.md) · [Prescribed perforated guards](../Schiffer_Ansh/scratchpad/soft-perforated-normal-guards-and-separated-arrays.md)

A finite continuation cover also gives an enclosure operator that preserves the full gradient energy of the physical tests. On an ellipse column its half-flux comparison strictly improves a fixed reporting disk's spectral count. [Twisted index and two-focus example](continuation-monodromy-and-the-twisted-one-wave-index.md)
