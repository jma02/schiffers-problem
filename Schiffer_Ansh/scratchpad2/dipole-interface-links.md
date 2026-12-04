# A uniform lower trace bound across a spanning tree of dipole interfaces

Consider any chamber \(\Omega\subset B_1\) with nine independent Dirichlet trial directions spanning a space \(V\) satisfying \(\int|\nabla u|^2\le(t+10^{-8})^2\int|u|^2\) for all \(u\in V\), with \(t=j_{1,2}\). The trial functions are extended by zero. Draw the circle \(r=a=j_{1,1}/t\) and **any** diameter, hence four cells. There are five open interfaces: the upper and lower semicircles, the middle part of the diameter, and the two outer straight arms. Give each interface \(e\) the number
\[
 T_e=\sup_{\substack{v\in V\\\|v\|_2=1}}\|\operatorname{Tr}_e v\|_{L^2(e)}.
\]
Then the interfaces with \(T_e>0.00025\) connect the four cells. This strengthens complete-cut exclusion to a positive link size. It requires neither a topology hypothesis on \(\Omega\) nor a comparison between its boundary and the five chosen interfaces.

## Experiment 1. Resolvent estimate on every cut configuration

For a minimal cut disconnecting the four-cell graph, let \(D\) range over its complementary components. There are the diameter cut, the circular cut and the four isolated-cell cuts. On every component there exists a continuous piecewise Lipschitz vector field \(b\) with \(b\cdot n\ge1\) almost everywhere on its boundary, \(\|b\|_\infty\le5\), and \(\|Db\|_{{\rm op},\infty}\le14\). Here is an explicit list, after rotation or reflection. Write \(x\) for the position vector, \(e_r\) for the radial unit vector and \(e_y=(0,1)\). Define \(F(r)=-3r/a\) for \(0\le r\le a\), extended linearly from \(-3\) to \(3\) on \([a,1]\).

| Component | \(b\) |
|---|---|
| Full inner disk | \(2x\) |
| Full outer annulus | \(F(r)e_r\) |
| Upper unit half-disk | \(2x-e_y\) |
| Upper inner half-disk | \(4x-e_y\) |
| Upper outer half-annulus | \(F(r)e_r-e_y\) |
| Full lower half-disk joined to upper inner half-disk | \(2x+e_y\) |
| Full lower half-disk joined to upper outer half-annulus | \(F(r)e_r+e_y\) |

The lower unit half-disk uses reflection. The eigenvalues of the derivative of the radial vector field are \(F'(r),F(r)/r\). The inequalities \(3/a<14,\ 6/(1-a)<14,\ 2a>1\) verify the uniform bounds, including at every circular side and along the straight cut. No boundary regularity of the unknown chamber enters this list.

Let \(z=(-\Delta^D_D)^{-1} h\) for \(h\in L^2(D)\). The vector-field Rellich identity for its zero Dirichlet trace gives
\[
 \int_{\partial D}|\partial_n z|^2
 \le 2\|b\|_\infty\|h\|_2\|\nabla z\|_2
   +(2\|Db\|_{{\rm op},\infty}+\|{\rm div}\,b\|_\infty)\|\nabla z\|_2^2
 \le19\|h\|_2^2 .
\]
The last estimate uses \(\lambda_1(D)\ge\lambda_1(B)>4\). For completeness, first take \(h\in C_c^\infty(D)\) and apply the divergence theorem away from corner disks of radius \(\varepsilon\). Every corner is a right angle or an angle \(3\pi/2\). The local mapping \((z-p)/(z+p)\) at a positive real intersection \(p\) of a centered circle and the diameter maps the circle and line to perpendicular straight lines; rotate or reflect at the other intersections. The harmonic Dirichlet solution near the corner then has the wedge sine expansion with leading exponent at least \(2/3\). The gradient is \(O(\varepsilon^{-1/3})\), so the little-circle contribution tends to zero. Passing to general \(h\) by density gives the stated \(L^2\) normal trace bound. The divergence identity only uses first derivatives of \(b\); its continuity across \(r=a\) cancels interior fluxes.

## Experiment 2. Approximate an arbitrary trial by a genuine cut trial

Let \(P\) denote Dirichlet-energy orthogonal projection from \(H^1_0(B)\) onto the direct sum of \(H^1_0(D)\) for a fixed minimal cut. Its defect \(u-Pu\) is harmonic on each component. Testing against the preceding resolvent, using the zero outer boundary trace on \(B\), and summing all components gives
\[
 \|u-Pu\|_{L^2(B)}
 \le 5\left(2\sum_{e\ {\rm cut}}\|\operatorname{Tr}_e u\|_{L^2(e)}^2\right)^{1/2}.
\]
The boundary factor two counts the faces of each actual cut. This follows from \(\int_D(u-Pu)h=-\int_{\partial D}\operatorname{Tr}(u)\,\partial_n z\) in each component and the uniform \(\sqrt{19}<5\) estimate. The identity extends from smooth tests by the ordinary trace theorem for these fixed Lipschitz components.

Every minimal cut uses at most three open interfaces, counting the two outer straight arms separately. If a cut consisted entirely of interfaces with \(T_e\le0.00025\), the projection would satisfy, using the sharper \(\sqrt{19}\) norm from Experiment 1,
\[
 \|u-Pu\|_2\le b_*\|u\|_2,\qquad b_*=\sqrt{19\cdot 6}\,(0.00025)
 \qquad (u\in V).
\]
Thus \(P\) is injective on the nine-dimensional trial space, it decreases energy, and its image there has frequency at most \((t+10^{-8})/(1-b_*)\). But
\[
 \sqrt{114}\,(0.00025)<1-\frac{t+10^{-8}}{t+0.019},
\]
so this would put nine Dirichlet cut trials below \(t+0.019\), contradicting Experiment 3 of the [quantitative complete-cut estimate](quantitative-dipole-cuts.md). If the positive links disconnected the graph, their complement would contain one of the minimal cuts, giving exactly this contradiction.

**Verification.** The numerical comparison, vector-field bounds and full cut spectrum are checked together by the [160-bit Arb calculation](dipole_cut_gap_check.py).

**What worked.** A Dirichlet harmonic projection turns weak traces on the physical trial space into a nine-dimensional true-cut trial space. The explicit Rellich multipliers give a uniform numerical norm bound even at the reentrant three-cell corners.

**What remains.** A live link supplies an unknown low-energy witness with positive trace. Turning that fact into a quantitative lower bound on the mass of a *different*, approximately resonant mode in adjacent cells still needs a transmission estimate. The trace witness is allowed to depend on the edge.
