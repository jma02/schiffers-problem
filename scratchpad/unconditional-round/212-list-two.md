# At most two candidates at native radius 2.355

Let a planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary lie in a closed disk of radius \(2.355/k\). For the full complex far field of any one prescribed plane wave, there are at most two matching obstacles in this class. A rival has no prescribed size, location or number of material components.

Scale to \(k=1\), center the native disk at the origin and rotate incidence to \(e^{ix}\). Modify one of the seven upper or axial supports from the [radius-\(2.35\) certificate](206-native.md). Replace \(-3x/8+y<79/16\) by \(-3x/8+y<81/16\), and reflect in the \(x\)-axis. The open polygon \(P\) consists of the following inequalities and their reflections.

| \(v\) in \(v\cdot X<b\) | \(b\) |
|---|---:|
| \((1,0)\) | \(125/16\) |
| \((1/4,1)\) | \(85/16\) |
| \((-3/16,1)\) | \(153/32\) |
| \((1/8,1)\) | \(159/32\) |
| \((-3/8,1)\) | \(81/16\) |
| \((-1,1)\) | \(233/32\) |
| \((-3/2,1)\) | \(157/16\) |

Suppose a candidate meets the complement of \(P\). At a point \(X\) maximizing its polygonal gauge and any maximizing facet \((v,b)\), one has \(v\cdot X\ge b\). For every competing facet \((w,c)\), \((bw-cv)\cdot X\le0\). The open half-plane beyond the supporting line belongs to the unbounded joint exterior, since the entire native disk lies strictly inside \(P\). At that wall point the native total \(U\) and its tangent derivative vanish, and \(U_{\tau\tau}=s U_v\) for some \(s\ge0\), with \(\tau=(v_y,-v_x)\). These conditions also hold when the normal derivative vanishes. This uses the one-sided wall and its tangent, including the case of two critical real quadratures. [Supporting-wall argument](172-walls.md)

The [verifier](212-list-two.py) uses the native radius \(471/200\) for the trace and real-energy bounds. The uniform farthest-wall guard at radius \(2.4048255\) first excludes \(r\ge32\). All supports are strictly outside the disk of radius \(5/2\). For every upper or axial facet the program checks the entire remaining support cone, with its closed edges relaxed to the strict guard level \(2^{-20}\). On the forward face it uses the 28 overlapping strips of the preceding certificate. The scalar energy, the two real energies and the conditional monopole test from the [support certificate](208-conditional-monopole.md) all use the original incident field and retain every angular order. Reflection of the experiment excludes lower faces as well, with no symmetry assumption on the native obstacle. A strict native enclosure can be used for the trace estimates, with boundary contact obtained by the established dilation limit. [Trace energies](180-quadrature-budget.md) · [Far guard](184-far-guard.md)

The 34 support-cone checks cover 652,904 polar boxes including all subdivision levels. The 28 forward strips close by level nine after 414,490 boxes. In the order displayed, the six oblique faces close at levels \(8,7,7,4,5,4\) after \(207911,7800,10028,4310,4230,4135\) boxes. Every check ends with zero unresolved boxes.

On \(P\) the exact cut-cell calculation at mesh \(1/14\) uses **10,919 upper-half cells**. Separating even and odd reflections gives at most three even and two odd Dirichlet modes at or below one. If three distinct candidates existed, the comparison tree would give one candidate with two disjoint bounded nonzero chambers. When a split enlarges the common exterior, its witness chamber belongs to the difference of two common exteriors that already contain the whole outside of the polygon. At a component replacement the witness lies inside the replaced component. Thus both witness chambers lie in \(P\). Each chosen chamber contributes its ground state below one and two independent real quadratures at one, hence six modes on disjoint supports. This contradicts the upper count of five. [Comparison-tree placement inside a convex enclosure](196-beveled-list.md) · [Reflection and exact inertia](205-symmetric-count.md)

The same five-mode argument extends the component restrictions for a last rival to this native radius. A rival strictly contained in the native obstacle is impossible. If the rival contains the native, one rival material component alone adds material and has enclosing radius strictly greater than \(j_{1,1}/k\). If neither contains the other, one component of the rival has disconnected intersection with each concentric disk of scaled radius in \([2.355,j_{1,1}]\); its boundary crosses almost every such circle at least four times. [Component and crossing proof](201-last-component.md)

Every distinct rival also has minimum enclosing radius **strictly greater than \(3.80/k\)**, even with a separately chosen center. Take disks of scaled radii \(2.355\) and \(3.80\) about the two centers. For intersecting disks, the [independent disk-union verifier](199-disk-union.py) bounds the number of modes through one by two for all center separations through \(1231/200\). It accepts 20 intervals of width at most \(1/4\) with mesh \(1/8\), and 20 intervals of width \(1/16\) on \([11/4,4]\) with mesh \(1/14\). An unequal pair would require a three-mode discrepancy in this union. Disjoint enclosing disks exclude a match by the gluing argument. [Independent-disk proof](199-rival-radius.md)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/212-list-two.py --jobs 8
python3 -IB scratchpad/unconditional-round/199-disk-union.py --native 2.355 --rival 3.80 --step 1/4 --refine-h 1/14
~~~
