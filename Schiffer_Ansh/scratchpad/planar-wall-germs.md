# A planar wall is analytic wherever the single-wave field continues across it

Let a complex Helmholtz field \(U\) be real analytic across a \(C^1\) plane curve near \(p\). Assume its two real components are linearly independent as functions on each neighborhood. This holds for any local continuation of a single-plane-wave total field, by continuation back to infinity. If either \(U=0\) or \(\partial_\nu U=0\) along the curve, the wall is real analytic at \(p\). In particular the assertion includes simultaneous critical points of both real components.

## Experiment 1. Resolve the wall at a critical zero

For a Neumann wall, pick \(v=\Re(\alpha U)\) with \(0\ne\alpha\in\mathbb C\) such that \(v(p)=0\). It is nontrivial by independence. For a Dirichlet wall any such real component already vanishes there. The first nonzero homogeneous Taylor term has degree \(m\ge1\) and is harmonic by the Helmholtz equation. In coordinates \((s,t)\) centered at \(p\) with horizontal tangent, the wall is \(t=g(s)\), where \(g(0)=g'(0)=0\). Its trace or normal derivative forces the leading polynomial to be \(c\Im(s+it)^m\) for Dirichlet or \(c\Re(s+it)^m\) for Neumann, with \(c\ne0\). This follows by dividing the boundary condition along \(s>0\) by \(s^m\) or \(s^{m-1}\) and taking the limit, using the harmonic polynomial basis.

Put \(w(s)=g(s)/s\), with \(w(0)=0\). For a Dirichlet wall the analytic function \(v(s,sw)/s^m\) vanishes at \((0,0)\) and its \(w\) derivative is \(cm\ne0\). The analytic implicit function theorem proves the assertion and uniqueness of a wall germ with this tangent.

For a Neumann wall, \(v_t=g'v_s\) on the graph. The functions \(s^{1-m}v_t(s,sw)\), \(s^{1-m}v_s(s,sw)\) extend analytically across \(s=0\) by the Taylor series. The latter has value \(cm\) at \((0,0)\). Their ratio \(F\) is analytic near \((0,0)\), and
\[
 F(0,w)=-\frac{\Im(1+iw)^{m-1}}{\Re(1+iw)^{m-1}}.
\]
In particular \(F(0,0)=0,\ F_w(0,0)=-(m-1)\). The graph ODE is \(s w'+m w=R(s,w)\) for \(s\ne0\), with \(R=F+(m-1)w,\ R(0,0)=R_w(0,0)=0\). Boundedness and integration give on either side
\[
 w(s)=\int_0^1 \tau^{m-1} R(\tau s,w(\tau s))\,d\tau .
\]
This equation has a unique small continuous solution, which is analytic. Indeed extend \(R\) holomorphically to a small complex bidisk. Choose a vertical radius \(\eta>0\) and then a horizontal radius \(\delta>0\) so that \(|R_w|\le m/2\) and \(|R(s,0)|\le m\eta/2\) on the relevant disks. The displayed operator maps the sup-norm \(\eta\)-ball of functions on \(|s|\le\delta\) into itself, with contraction factor \(1/2\). Iteration from zero gives a holomorphic solution in the interior by uniform convergence. The contraction on the real interval gives the same solution there, including the original continuous \(w\) after shrinking the interval. Hence \(g(s)=sw(s)\) is analytic with a unique allowed germ for this tangent.

**What worked.** The angular derivative at a critical Neumann direction has the favorable coefficient \(-m\) after removal of the tangent. This excludes nonanalytic branches even at a simultaneous critical point. **Where it stops.** A known analytic extension of the field through the candidate curve is essential. Equality of exterior fields on only one side of two touching physical walls does not supply that extension.

## Experiment 2. A single nonanalytic point per true boundary component at low frequency

Let \(D\) be any fixed bounded planar \(C^2\) sound-hard obstacle with connected exterior. Suppose each connected boundary component contains at least one point where its curve germ is not real analytic. For all sufficiently small \(k>0\), one incident plane-wave far field identifies \(D\) among every admissible \(C^2\) competitor. The competing obstacle can be disconnected, analytical everywhere or nonanalytical, and arbitrarily large initially. The threshold depends on \(D\).

The [low-frequency field estimate](hard-low-frequency-ovals.md) gives \(\sup_{\mathbb R^2\setminus D}|u^s|<1\) for any fixed such \(D\) at sufficiently small \(k\). The phase flux comparison in [the disk experiment, section 2](hard-disk.md) uses only this inequality and the two smooth individual Neumann boundaries. Thus any equal-data rival \(D'\) satisfies \(D'\subseteq D\). If one boundary component \(\Gamma\) of \(D\) is disjoint from \(\overline{D'}\), the rival's field is analytic in a neighborhood of the entire \(\Gamma\), and it satisfies the homogeneous Neumann condition there by agreement from the outer side. Experiment 1 then makes every point of \(\Gamma\) analytic, contrary to hypothesis.

Every component \(\Gamma\) therefore touches the rival. At any such point nesting and \(C^2\) regularity force a common tangent, the same interior side, and exposure to the unbounded exterior of \(D\). The [planar one-sided contact lemma](hard.md) proves local coincidence there and along \(\Gamma\) by open-and-closed propagation. Its local proof applies to individual boundary components even for disconnected obstacles. Since all true boundary components are included in \(\partial D'\), a point in \(D\) belonging to the rival's open exterior could not connect to infinity without crossing \(\partial D'\). Connectedness and regular openness now imply equality.

**What worked.** Analyticity was proved at each exposed point, so one specified nonanalytic germ on each true component suffices. The rival requires no regularity beyond that in the setup. **Where it stops.** A fully analytic true component permits continuation of a rival field through its boundary under this test. This argument gives no size-independent conclusion from nonanalyticity alone.
