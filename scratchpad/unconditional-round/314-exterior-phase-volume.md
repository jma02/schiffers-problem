# How much of each pressure phase must be visible outside the true obstacle's enclosure?

Fix one traveling plane wave and its full complex far field at \(k>0\) in \(\mathbb R^n\), \(n\ge2\). Suppose the true sound-soft solid \(D\) lies in the closure of a known bounded Lipschitz open set \(B\) with connected exterior. The solid is the closure of its nonempty interior and has connected exterior. Use the variational Dirichlet condition, so the wall may be rough and the obstacle may be disconnected. A rival satisfies the same assumptions and may have any size.

Continue the measured exterior wave from infinity through the exterior of \(\overline B\) and add the incident wave to obtain \(U\) there. In \(\{x\notin\overline B:U(x)\ne0\}\), discard the connected component containing the far exterior. Denote the union of the remaining components by \(T\). This is a bounded open set computable in principle from the exact data and \(B\). A path in the discarded component already takes a microphone to infinity without passing through zero pressure. Only \(T\) can contain the exterior portion of a bounded chamber of the true field.

Choose any finite list of clock phases \(\theta_j\) and nonnegative weights \(w_j\) with positive sum. Define
\[
 m(\phi)=\sum_{j:\cos(\phi-\theta_j)>0}w_j,\qquad
 M=\max_\phi m(\phi),\qquad
 v_k=|B_1|(j_{n/2-1,1}/k)^n .
\]
Thus \(v_k\) is the volume of the ball with first Dirichlet eigenvalue \(k^2\). A sufficient condition for the full one-wave list to be a singleton is
\[
       M|B|+\int_T m(\arg U(x))\,dx\ \le\ v_k\sum_j w_j.             \tag{1}
\]
Overestimates of the individual observed volumes with \(\Re(e^{-i\theta_j}U)>0\) are valid in (1). The test needs neither an assignment of these components to a chamber nor a second incident wave.

## Proof

On a bounded nonzero chamber \(C\) of \(U_D\), every quadrature \(q_j=\Re(e^{-i\theta_j}U_D)\) is a nonzero real Dirichlet eigenfunction at \(k^2\). Its companion quadrature is independent, since a linear relation would continue to the incident sine and cosine at infinity. Simplicity of the positive ground state in \(C\) makes both quadratures orthogonal to it. Thus \(q_j\) takes both signs. Its positive part has Rayleigh quotient \(k^2\). Faber–Krahn gives \(|C\cap\{q_j>0\}|\ge v_k\). The same argument works at a rough wall: the zero-extended field localized by a cutoff equal to one on the bounded chamber lies in the Dirichlet space of the nonzero set, and projection onto \(C\) preserves this space. The positive part can equivalently be treated by rearrangement after extension by zero. [Variational chamber projection](312-rough-recovery.md) · [Rayleigh–Faber–Krahn inequality](https://encyclopediaofmath.org/wiki/Rayleigh-Faber-Krahn_inequality)

For \(h\) disjoint bounded chambers, sum over the chambers and phases. Outside \(\overline B\) their nonzero points lie in \(T\). Inside \(B\) they avoid the whole solid. Consequently
\[
    h v_k\sum_j w_j
     \ \le\ M(|B|-|D|)+\int_T m(\arg U)\,dx .                        \tag{2}
\]
The wall of the Lipschitz enclosure has zero volume. Since \(|D|>0\), (1) rules out even \(h=1\). Also \(M\ge\frac12\sum_jw_j\), by averaging over \(\phi\), so (1) implies \(|B|\le2v_k\).

Here is why this actually identifies the obstacle. With no bounded chamber, the entire nonzero exterior of \(D\) is connected. If \(K\) matches \(D\), let \(G\) be their unbounded common exterior. The fields agree on \(G\). In the native exterior the function \(1_G U_D\) is locally Sobolev: localize the rival's zero-extended field there and project onto the component \(G\) of the common exterior. Dividing by \(U_D\) on its nonzero set gives a Sobolev indicator. Its weak gradient vanishes and it equals one near infinity. Thus \(G\) has full measure in the native exterior. Regular closedness of \(K\) then gives \(K\subset D\), since any protrusion would bring an open material ball into that exterior. [Details of the component argument](312-rough-recovery.md#recovering-the-field-for-competitors-of-arbitrary-size)

If \(K\subsetneq D\), choose a point of \(\operatorname{int}D\setminus K\) with \(U_K\ne0\). Such an open material difference exists by regular closedness, and the analytic field cannot vanish throughout it. In the connected nonzero chamber of \(K\) containing that point, the native zero extension divided by \(U_K\) equals \(1_{E_D}\) almost everywhere. Indeed the fields agree on \(E_D\) and the native field vanishes on \(D\). This Sobolev indicator is constant and is zero on the open material difference. The chamber therefore misses the open set \(E_D\) and lies in \(D\setminus K\). Its two sign sets require at least \(2v_k\) of volume. But \(|D\setminus K|<|B|\le2v_k\), since \(K\) has positive volume. This proves (1).

## Counting windings at arbitrary size

There is a stronger form of (2). Give each chamber \(C\) weight one, or weight \(g\) if its phase has nonzero winding on some loop and every loop winding in \(C\) is divisible by the positive integer \(g\). Then \(h\) in (2) may be replaced by the sum of these weights. This uses the winding of the full chamber.

Indeed the phase on \(C\) then has a continuous lift modulo \(2\pi g\), locally given by the usual smooth argument. The image of a loop of nonzero winding covers that entire lifted circle. For a fixed \(\theta_j\) the positive half-plane on this cover consists of \(g\) open phase intervals. Each has nonempty open inverse image. A positive nodal domain of \(q_j\) in \(C\) stays in just one such interval. Choose one nodal domain from each interval. Restricting the positive part to any such domain and extending by zero preserves the Dirichlet condition, and testing the equation gives Rayleigh quotient \(k^2\) on each of them. Thus \(|C\cap\{q_j>0\}|\ge g v_k\). Summing proves the assertion. For a pressure superlevel that only has even winding above a positive threshold, the cutoff trials give the corresponding area bounds with a controlled error. [Superlevel version and measured sign components](314-superlevel-winding.md#two-distinct-measured-exterior-components-of-each-sign)

## What several phases add

In the plane use \(v_k=\pi(j_{0,1}/k)^2\). At \(kR\le2.367\), when \(B\) is the true enclosing disk, a distinct rival requires
\[
 |\{x\in T:\Re(e^{-i\theta}U(x))>0\}|
 \ \ge\ v_k-|B|+|D|
 \ >\ \pi(j_{0,1}^2-2.367^2)/k^2
 \qquad\text{for every }\theta .                                    \tag{3}
\]
Indeed a proper submatch with no native chamber was just excluded whenever \(|B|\le2v_k\), so a rival requires \(h\ge1\) in (2). One angle with too little observable area suffices for uniqueness. More generally the all-angle lower bound is positive for every \(kR<j_{0,1}\). If all pressures in \(T\) lie in a closed half-plane through the origin, the opposite open half-plane has volume zero. This gives uniqueness through \(kR=j_{0,1}\), including equality because the true material occupies positive volume.

In (3) the rightmost bound exceeds \(0.567/k^2\). If one measures only outside the larger circle of radius \(2.38/k\), at least \(0.372/k^2\) of **each** sign must still occur there. If every winding in the full chamber is even and some winding is nonzero, each sign must occupy more than \(18.54/k^2\) outside that circle, since its two lifted sectors share the same inner disk. The arithmetic check uses a rational lower bound on \(j_{0,1}\) from the alternating Bessel series. All three bounds concern portions of that chamber, and hence also hold for the observable superset \(T\).

Three clock phases can detect a shortage missed by every single angle and every opposite pair. Take the equally weighted phases \(0,2\pi/3,4\pi/3\). At most two have positive projection at any one spatial point, so \(M=2\). As a control for the volume inequalities, measure volumes in units of \(v_k\), take \(|B|=0.65\), and give \(T\) volume \(0.5\) in each of three narrow phase intervals centered on those angles. With half-width below \(\pi/6\), any open semicircle contains at least one whole interval. Each of the three selected semicircles contains exactly one. Every single-phase left side is at least \(1.15\), and the opposite-pair sum is \(2.15\). The three-phase left side is \(2(0.65)+1.5=2.8<3\) and certifies a shortage. These numbers test the comparison rule on a phase distribution; they are not presented as a measured scattering example. [Exact arithmetic check](314-phase-volume.py)

Taking an opposite pair in (1) recovers the area test \(|B|+|T|\le2v_k\), since a nonzero real quadrature has zero set of volume zero in the exterior. In particular, at \(j_{0,1}<kR\le\sqrt{2}\,j_{0,1}\) the same method can still certify individual planar data. The area of \(B\) alone prevents (1) from ever succeeding when \(|B|>2v_k\). Even within this range, the estimates do not put an upper bound on the required observed phase volumes for every attainable field. The explicit radius for uniqueness based solely on the true size remains \(2.3005/k\).

## A strict test persists under finitely many coefficient checks

Here take \(B\) to be the fixed planar source disk. For the one-sided \(C^{1,\mathrm{Dini}}\) class of true obstacles, a strict instance of (1) around a reference exterior field \(U_*\) holds throughout a neighborhood defined by finitely many measured far-field Fourier coefficients. Each exact pattern in that neighborhood identifies its true solid among all regular closed rivals with connected exterior. The reference can also be an exterior limit of fields in this class. The coefficient cutoff and tolerance depend on the reference and the strict margin.

Use the common outer guard and compactness on every strictly exterior collar. If every cutoff and tolerance failed, take a sequence matching the first \(j\) coefficients of \(U_*\) within \(1/j\) but violating (1). A locally uniformly convergent subsequence has limit \(U_*\), since all exterior angular coefficients agree. For almost every exterior point \(x\), the limiting quadratures tested there are nonzero, so all the signs stabilize. If \(x\) belongs to the unbounded nonzero component for \(U_*\), join it to the outside of the guard by a compact nonzero path. Its pressure stays nonzero for all sufficiently late fields, hence \(x\notin T_j\). Thus the integrands \(\mathbf1_{T_j}m(\arg U_j)\) have pointwise upper limit bounded almost everywhere by \(\mathbf1_{T_*}m(\arg U_*)\). They are bounded by \(M\) in a fixed finite-volume guard, so the reverse Fatou inequality proves upper semicontinuity of the observed term. This contradicts the strict margin. [Compactness and finite-coefficient argument](211-finite-readings.md)

For example, the centered physical disk at \(kR=3\) has nonvanishing exterior pressure by the existing disk certificate. Here \(T=\varnothing\); an opposite pair of clock phases gives a strict margin of \(\pi(2j_{0,1}^2-9)/k^2\). The earlier spectral test for disk reference data reaches larger radii. The phase-volume test also admits reference fields with visible regions cut off from infinity. Neither argument prescribes a universal cutoff for all possible data. [Disk pressure certificate](../soft-disk-2d.md) · [Earlier disk-reference result](211-finite-readings.md)
