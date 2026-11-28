# Schiffer's Problem

Research notes and numerical experiments on inverse obstacle scattering:
can finitely many incident plane waves at one fixed frequency determine an
obstacle from its far-field patterns?

- [Problem setup](problem_setup.pdf)
- [Research notes and reproduction instructions](scratchpad/README.md)

The notes report partial results, not a general proof or counterexample.

**One prescribed plane wave leaves a finite list of compatible sound-soft obstacles.** Fix any positive frequency and the full complex far field. In every dimension \(n\ge2\), the theorem covers bounded obstacles with connected exterior and \(C^{1,\mathrm{Dini}}\) walls. In the plane it also covers Lipschitz walls with a tangent except at finitely many points, with no common bound on the number of corners. Whether a single wave can have two distinct candidates remains open. [Read the manuscript](finite_list.pdf) · [LaTeX source](finite_list.tex)

**For \(C^2\) obstacles, every ambiguous datum has an enclosure containing exactly two candidates.** Theorem 84 holds for the full \(C^{1,\mathrm{Dini}}\) class or with \(C^2\) walls throughout. The enclosure can be found inside the filled union of any specified matching pair. Choose an inclusion-minimal filled union of distinct candidates contained there. It contains exactly two, and they differ on just one of its material components. Every further candidate extends outside it. If the field of this enclosure has no bounded chamber, these two exhaust the full list. [Two-candidate enclosure](finite_list.pdf#page=124)

**If the fluid outside two matching obstacles is connected, every other candidate meets their material intersection.** More generally, three candidates with no material point common to all three must leave a fluid ball that each of their three pairs cuts off from infinity. The three total fields take pairwise distinct values there. For any finite list with empty common material, Theorem 165 finds three members with this property. It uses the original plane wave in every dimension \(n\ge2\). [Three-candidate theorem](finite_list.pdf#page=248) · [Compulsory overlap and list count](finite_list.pdf#page=249)

**Three candidates with empty material intersection must differ even after a change of phase basis.** On one fluid ball trapped by all three pairs, the real and imaginary parts of their three fields span pairwise different two-dimensional spaces of functions. Consequently, if two obstacles have the same real solution space on each common-fluid pocket, every other candidate shares a material point with both. The change of basis may vary between pockets. [Theorem 171](finite_list.pdf#page=258)

**The original measured pattern tests a proposed rival through the Dirichlet modes between the two walls.** When the prescribed frequency is nonresonant in one material component of the verified obstacle inside the varying enclosure, the rival matches exactly when the measured angular column belongs to the span of the patterns radiated by those modes. At resonance, the remaining test uses finitely many computed integrals on one material component. Theorem 170 also bounds a proposed family's size using the spectrum left after cutting its enclosure along all the walls. [One-column test](finite_list.pdf#page=254) · [Whole-family spectral count](finite_list.pdf#page=256)

**Starting from one matching obstacle, three local changes describe the entire list.** One can replace an original material component by a proper filling, install a solid bounded by a compact zero wall of the exterior field, or take the opposite filling on a component where the two obstacles cross. Changes on disjoint closed solids can be combined independently at the original incident wave. Theorem 156 counts every candidate exactly once by these choices. At an inclusion-minimal obstacle with no compact zero walls and residual rank one, there is at most one crossing component. If it occurs, the list size is one plus the product of the hidden filling counts in its rooms. Whether any such crossing can pass the original plane-wave test remains open. [Whole-list formula and proof](finite_list.pdf#page=237)

**Wall area gives explicit thresholds for lists of length one and two.** Let \(A\) contain the walls of the candidates being counted. Let \(S_*\) be the surface area of a ball with twice the volume of the ball whose first Dirichlet eigenvalue is the prescribed \(k^2\). In dimension \(n\ge2\), wall area \(\mathcal H^{n-1}(A)\le S_*\) allows at most one candidate, and \(\mathcal H^{n-1}(A)\le(1+2^{-1/n})S_*\) allows at most two. Theorem 158 also bounds the logarithm of the list length linearly by the screened capacity of \(A\). Common wall patches are counted once. Corollary 159 gives a separate test starting from a single verified obstacle, using its exterior field and the scattering contribution of each component. [Wall bounds](finite_list.pdf#page=240) · [Single-candidate uniqueness test](finite_list.pdf#page=243)

**One trapped pocket can force four or more inclusion-minimal candidates.** Take two distinct inclusion-minimal obstacles. If a common-fluid pocket touches \(t\ge2\) variable components of their ordinary union, and the real and imaginary parts of the two native fields span the same real space there, their filled union contains at least \(2^t\) global minima. The two fields can differ on the pocket. [Pocket exchange and proof](finite_list.pdf#page=244)

**At a crossing, each obstacle's exposed wall has to reproduce the scattering contribution of the other obstacle's buried wall.** For two connected candidates and their filled union, Corollary 162 proves that these opposite pieces have the same angular moments for the real and imaginary parts of the wall source and the same matrix of signed energies. Both comparisons use the original incident plane. Given one verified candidate and a proposed division of its wall, Theorem 161 can therefore rule out proposed locations for the other candidate's exposed and buried faces separately. [Wall-source tests](finite_list.pdf#page=245) · [Crossing identity](finite_list.pdf#page=246)

**A bounded region of disagreement with only two or three independent Dirichlet modes determines the far field once its path to infinity is specified.** The incident plane is fixed and the rest of the obstacle can be unknown. At general multiplicity \(m\), all patterns possible with the same region and path lie in an affine space of complex dimension at most \(\lfloor m/2\rfloor-1\). For a single measured pattern, more than \(\lfloor m/2\rfloor\) distinct translated copies of such a region force the obstacles to block its path to infinity after alignment. [Room theorem and translation test](finite_list.pdf#page=247)

**Two candidates cannot share the same nonzero translation relation on their entire walls.** Fix real vectors \(a,b\), with at least one nonzero, and write \(U\) for each candidate's total field and \(\nu\) for its outward normal. At most one candidate can satisfy \((a\cdot\nu)\partial_\nu\Re U+(b\cdot\nu)\partial_\nu\Im U=0\) on its entire boundary. This holds in every dimension for \(C^2\) walls, including disconnected obstacles. Theorem 152 also gives a spectral exclusion from the same measured wave. If the far-field intensities differ in two opposite directions, a bounded region of disagreement with a double Dirichlet eigenvalue cannot have a nonzero real eigenfunction extending to all of space. [Whole-list trace test](finite_list.pdf#page=233) · [Room and spectral tests](finite_list.pdf#page=229)

**A closed zero wall at a minimal obstacle reduces the rank available for counting other minima.** For each inclusion-minimal candidate \(M\), let \(r_M\) be its sheet rank, \(m_M\) the number of compact admissible zero walls of its exterior field, and \(i_M\) the number of ways to select walls with disjoint filled interiors and boundaries, including the empty selection. Theorem 148 bounds the entire list by \(\max_M i_M 2^{r_M-m_M}\). If a third minimum misses an exposed crossing point of the filled union of all minima, or three distinct material components pass through that point, Theorem 149 lowers the full-list bound from \(2^R\) to \(3\cdot2^{R-2}\), where \(R=\max_M r_M\). [Whole-list bound](finite_list.pdf#page=222) · [Crossing count](finite_list.pdf#page=225)

**If there are two distinct inclusion-minimal obstacles, their filled union contains a crossing with exactly two minimal candidates.** This holds in every dimension, including for disconnected obstacles. Only one material component varies. Every additional candidate inside this enclosure is disconnected and comes from one of the two minima by installing a disjoint selection of compact zero walls strictly inside that component. This gives the exact number of additional candidates from the two fields. More generally, a join of minima with \(q\) nonsmooth components contains a smaller enclosure with exactly \(2^q\) minimal candidates, with two independent choices per component. [Two minima and the full list in their enclosure](finite_list.pdf#page=206) · [Independent choices across components](finite_list.pdf#page=207)

**A crossing rival must separate the exposed and buried parts of the reference wall along zeros of its normal derivative.** If the nonzero part of the normal derivative is connected on each wall, the entire list, including disconnected obstacles, is determined by the fillings inside the reference and the compact zero walls outside it. [Wall test and exact count](finite_list.pdf#page=210)

**A connected rival crossing both walls of a strictly nested planar pair requires a vortex of each sign between them.** More generally, if \(M\) distinct connected rivals cross both walls, the field has at least \(M\) positive and \(M\) negative vortices in the intervening fluid. If that fluid has no vortex of nonzero winding, every candidate inside the outer wall either lies inside the inner obstacle or equals a disk bounded by one of the successive zero curves, up to and including the outer wall. This classification includes disconnected candidates. [Crossing bound](finite_list.pdf#page=196) · [Full list inside the outer wall](finite_list.pdf#page=199) · [Count including exterior candidates](finite_list.pdf#page=203)

**Disagreements between two candidate fields in distinct trapped fluid pockets cannot cancel.** In any dimension, a single angular integral tests agreement on every pocket of common fluid. For walls meeting transversely it amounts to comparing the angular integral over the buried faces of the ordinary intersection against the measured pattern. [Pocket independence and intersection formula](finite_list.pdf#page=204)

**Every room at an isolated crossing contributes an independent complex far-field pattern.** In any dimension, divide the exposed wall of the varying component according to the adjacent fluid room of the opposite candidate. Integrate the measured normal derivative separately on each group of faces. The resulting angular patterns must be linearly independent. If a dependence occurs at an actual matching pair, that component has zero total contribution and can be removed to give a third candidate inside the pair’s enclosure. Theorem 132 also gives a lower bound on the error from omitting one or more rooms. [Radiation theorem](finite_list.pdf#page=190) · [Independence and omission bound](finite_list.pdf#page=192)

Corollary 133 counts the Dirichlet modes needed on both sides of a crossing, including configurations with trapped fluid. Corollary 134 gives a separate way to construct a third candidate inside a nested or crossing pair. A closed regular zero surface of one real phase is either a wall that can be installed or has both signs of the other phase on it. In the plane the latter requires two vortices of opposite winding on that curve. [Spectral count](finite_list.pdf#page=194) · [Closed-wall construction](finite_list.pdf#page=195)

**One can prescribe a minimal connected candidate and keep it in the isolated pair.** More generally, any two inclusion-minimal connected candidates can be linked inside their filled union by a chain of pairs, each enclosure containing exactly its two endpoints among connected candidates. Thus \(h\) such minima require at least \(h-1\) pairwise incomparable pair enclosures. For the full list, Theorem 128 shows what happens if the chosen candidate drops out. All remaining candidates acquire a compulsory whole material component. If each candidate has at most \(m\) components, this can happen at most \(m-1\) times before an enclosure contains exactly two candidates of any kind. [Prescribed candidate](finite_list.pdf#page=185) · [Paths between minimal candidates](finite_list.pdf#page=186)

**Vortices inside a planar crossing bound the number of additional connected candidates.** On either side, each room of the filled union outside the chosen obstacle already requires one vortex. The total number of vortices left after counting one per room bounds how many further connected candidates inside the union can extend outside that obstacle. With exactly one vortex in each room, Theorem 131 counts the whole list inside the union, including disconnected candidates. Theorem 130 also tests inclusion among joins after their closed zero walls have been reopened, using vortex positions and the connections between the original material components. [Room count](finite_list.pdf#page=189) · [Join inclusion](finite_list.pdf#page=187)

**A planar crossing can determine the entire list, including disconnected obstacles.** Suppose two connected \(C^2\) candidates cross and at least one exterior field has exactly one vortex, an isolated zero of nonzero phase winding. Their filled union is the greatest matching enclosure. If it is the two-candidate enclosure of Theorem 84, those two exhaust the full list. Without isolation, Corollary 127 gives an exact count using the candidates inside one owner and the closed zero curves of both fields. If each owner has one vortex, every further connected candidate lies strictly inside their intersection and its own field has at least three vortices. [Full list at a crossing](finite_list.pdf#page=184)

**The planar field can force a third candidate inside a proposed pair.** For a strictly nested connected pair, let \(N\) count the nonzero chambers in the shell and \(V\) the vortices in the inner candidate's entire exterior. At least \(N-2V+1\) additional candidates lie between the two when this number is positive. Each comes from filling a smooth closed curve on which the original field vanishes. Theorem 125 gives a corresponding test for each discrepancy room of a crossing pair using only its own vortices. In every dimension Theorem 118 detects such compact walls by linear equations on chamber values away from the unresolved singular set. [Nested construction](finite_list.pdf#page=180) · [Crossing-room construction](finite_list.pdf#page=182) · [Compact wall test](finite_list.pdf#page=173)

Theorem 113 gives an exact test for the rest of the list. Starting with a two-candidate enclosure \(W\), identify \(t\) distinct connected candidates that strictly contain it. If their number equals the rank of the chamber assignments allowed by the field of \(W\), the full list consists of the two inside \(W\) and those \(t\) enclosures. This counts disconnected candidates as well and applies when the boundary of \(W\) has a corner. Theorems 119–121 account for walls that enclose only part of a reference obstacle. At a crossing with one remaining independent chamber choice on each side after accounting for the closed walls, the only additional unknown count comes from candidates strictly inside both owners. [Exact enclosure count](finite_list.pdf#page=167) · [Planar chamber rank](finite_list.pdf#page=174) · [Exact crossing count](finite_list.pdf#page=177)

**In every dimension, each enclosing obstacle beyond the longest nested chain costs an extra bounded chamber.** Take an inclusion-minimal connected candidate \(M\). Let \(t\) count its connected strict enclosures, \(h\) be the length of their longest chain, and \(b\) count bounded components where the exterior field is nonzero. If \(J\) is the filled union of the connected list, its length satisfies \(L_c\le 1+b(M)-b(J)-(t-h)\). If every minimal member attains the chamber bound \(b(M)-b(J)=L_c-1\), all nonminimal connected members form a single nested chain, each enclosing every minimal member. Theorems 109–110 also bound the rank of the chamber assignments when several walls cross, allowing disconnected rivals. [List bound and chain structure](finite_list.pdf#page=166) · [Rank and binary choices](finite_list.pdf#page=162)

For a planar inclusion-minimal connected candidate with at most one vortex, either all connected candidates form a chain or there is exactly one other connected candidate and their walls cross. Theorem 114 shows that a strictly nested planar pair needs at least one vortex beyond the total multiplicity of the interior stream saddles between its walls. If both fields of a crossing pair have exactly one vortex, their two exterior openings must be 90° and 135°, or 120° and 120°. In the first case Theorem 117 leaves only three pairs of lower vanishing orders. [Planar chain or pair](finite_list.pdf#page=155) · [Vortices between nested walls](finite_list.pdf#page=168) · [Winding at two crossings](finite_list.pdf#page=171)

For a verified connected planar wall, Theorem 102 bounds the number of connected incomparable rivals using the vanishing orders of its two native real phases at critical wall points. Theorem 105 bounds the strict Dirichlet index in each region adjoining an exposed switch, including when there are trapped pockets. In any dimension Theorem 107 tests component exchanges across such pockets, and Theorem 108 gives a geometric exclusion test for candidates buried behind an analytic wall patch. [Wall count](finite_list.pdf#page=153) · [Switch indices](finite_list.pdf#page=157) · [Component exchanges](finite_list.pdf#page=160) · [Buried candidates](finite_list.pdf#page=162)

**Some matching pairs force a third candidate.** In the plane, suppose the common exterior of two distinct candidates is connected and every component has a nonzero individual far field. Remove the shared components and take the span of each candidate's remaining component far fields. If the two spans intersect in dimension \(q\), at least \(q+1\) obstacles in their filled union give the same measured wave. Theorem 93 constructs them by exchanging whole components. An isolated crossing pair under these hypotheses must therefore have \(q=1\). [Component exchanges and their proof](finite_list.pdf#page=138)

For a proposed crossing enclosure, Theorems 87–88 recover the whole material component owning a marked open face in every dimension. The adjacent faces determine two groups, and each generating candidate must supply a whole group on the crossing component. For connected incomparable obstacles the enclosure determines at most one unordered pair that generates it, recoverable from two faces at any switch. A further connected candidate inside the enclosure must be buried or have one of the additional tangent directions permitted by the measured field at a switch. [Wall recovery and pair count](finite_list.pdf#page=127)

Theorem 89 determines exactly which regions behind those exposed components contain hidden material in each member of an isolated pair. Its local far-field test also applies to the smaller member of a nested pair. When one real projection of a nonzero regional source vanishes, Theorem 90 recovers a real eigenfunction throughout that region. Its nodal domains give a finite list of possible inner walls. Corollary 92 bounds the number of inclusion-minimal fillings by \(\lfloor 2^{b/3}\rfloor\), where \(b\) counts the nodal domains compactly contained in the region. [Regional measurements and hidden-wall tests](finite_list.pdf#page=133)

Theorem 94 bounds **all** fillings in a rank-one region by \(2^{I-\nu}\), where \(I\) counts its eigenvalues strictly below \(k^2\) and \(\nu\) counts the nodal domains of the recovered real phase. At \(I=\nu\) a single continuation recovers the only possible filling. When both real projections radiate independently, Theorem 95 generates a finite list from the first phase and tests the second against finite-dimensional spaces of boundary normal derivatives. Explicit circular data admit exactly \(N\) local fillings for any prescribed \(N\). Their field decays at infinity and cannot come from the prescribed incident plane wave. [Spectral count](finite_list.pdf#page=142) · [Two-phase test and local example](finite_list.pdf#page=144)

Theorem 96 gives a finite list directly from a single real quadrature of the measured exterior wave. Theorem 97 identifies the original physical list as all minimizers of one predicted real backscatter value on this larger list. Twice a candidate’s score above the minimum equals its squared error in the full complex far field. Distinct obstacles could still attain the same minimum. [Scalar exterior theorem](finite_list.pdf#page=147) · [Backscatter identity](finite_list.pdf#page=148)

For two proposed connected obstacles, Theorem 99 tests the prescribed plane wave using the Dirichlet eigenfunctions in the bounded regions between each obstacle and their filled union. It allows the native waves to differ in trapped pockets. Theorem 100 gives a convex test with a strict gap whenever the direction fails, and Corollary 101 characterizes all matching directions of the pair. For an isolated pair with several material components, the same test of linear membership uses the total field of the components shared outside the varying component. [Bounded-region test](finite_list.pdf#page=150) · [Convex test](finite_list.pdf#page=151) · [Shared components](finite_list.pdf#page=153)

Theorems 80–81 give a local count when the last possible chamber choice at an inclusion-minimal obstacle has crossing walls. All rivals agree outside one component \(P\) of the proposed fill. Inside it, they share the whole obstacle components that supply its exposed rival walls. One rival requires at least three Dirichlet eigenvalues of \(P^\circ\) strictly below \(k^2\). Two rivals require at least six. After subtracting the far fields of the compulsory components, any residual radiation must have sources strictly inside \(P\). If the residual vanishes, the compulsory components already form a matching obstacle. [Crossing count](finite_list.pdf#page=116) · [Residual far field](finite_list.pdf#page=118)

When only one nonzero chamber choice survives, Theorem 76 describes the entire list relative to a verified obstacle. If the proposed fill is admissible and the reference is inclusion-minimal, the two are the whole list. If the proposed fill has a transverse switch, every rival extending outside the reference must miss a known open part of the reference wall. Opening that part gives one smaller solid containing all those rivals. The continuation from the other side of the wall can exclude the choice even with trapped pockets of common fluid. In the plane, an exposed crossing on a component whose third Dirichlet eigenvalue is at least the measured frequency squared requires disconnected material overlap and a bounded pocket with two different fields. [Last chamber choice](finite_list.pdf#page=110) · [Planar overlap bound](finite_list.pdf#page=112)

For a proposed strictly nested pair, Theorem 79 gives a finite spectral exclusion test using the normal derivative from the original plane wave. At a mismatching shell doublet one scalar moment, chosen using the measured field, suffices to exclude all admissible inner walls between sufficiently close fixed inner and outer bounds. At multiplicity \(m\) the test needs at most \(\max(m-1,0)\) moments. [Conormal test at resonance](finite_list.pdf#page=114)

Theorem 72 sharpens the finite-list theorem. A smooth wall must follow its tangent through a crossing of zero surfaces. This gives linear equations on which chambers a rival can fill. Let \(r_D\) be the dimension left by these equations for a verified obstacle \(D\). At most \(r_D\) connected rivals extend outside it. A full list of size \(L\) requires \(r_M\ge\lceil\log_2 L\rceil\) at some inclusion-minimal member \(M\). Any inclusion-minimal member of rank zero certifies uniqueness. In every dimension, at most \(r_D\) geometric tests on an admissible reference field recover the individual new walls for all its admissible enlargements. In the plane, even for disconnected references, the number of connected rivals extending outside is bounded by the number of closed zero curves plus the cycle rank of the zero arcs joining material components. [Independent chamber choices](finite_list.pdf#page=105) · [Reconstructing enclosing obstacles](finite_list.pdf#page=107) · [Planar cycle count](finite_list.pdf#page=109)

Theorem 67 counts rivals from any one verified obstacle \(D\). If its exterior total field has \(b(D)\) bounded nonzero chambers, at most \(b(D)\) distinct connected candidates extend outside \(D\). One marked point per chamber interface in a spanning tree tests containment of every proposed match. In the plane, Theorem 68 shows that any smooth rival extending outside \(D\) requires a closed zero curve or a cycle of zero arcs joining components of its wall. [Counting rivals from one reference field](finite_list.pdf#page=97)

Theorem 69 recovers the only possible connected planar obstacle owning a marked wall arc by following one chain of forced choices. Starting from the measured exterior alone, Corollary 70 recovers the entire connected list with at most \(H+1\) trials and \(H(H+3)/2\) exact point operations, where \(H\) bounds the remaining chamber count. The search also handles disconnected obstacles with no prior component bound. Theorem 71 uses the incident and outgoing phases to prove that any local Helmholtz solution algebraic in the two measured quadratures is a constant linear combination of them. It gives a volume test that can leave at most two solids even in the variational class. [Planar list recovery](finite_list.pdf#page=100) · [Rigidity of the measured field](finite_list.pdf#page=102)

Theorem 64 strengthens the energy cost of a second candidate. In the plane each bounded chamber \(C\) of a matching field requires \(\int_C|w|^2>|C|/2+0.9627/k^2\), where \(w\) is its scattered wave. The proof identifies a nonnegative energy density that can be integrated over the entire possible chamber region. A sufficiently small budget on every branch of the measured field forces a singleton. The theorem gives a dimension-dependent bound in higher dimensions. [Chamber energy and the full list](finite_list.pdf#page=93)

Theorem 65 gives an exact planar test after the first crossing into a bounded chamber. If the proposed remaining solid is connected, the two fields join precisely when their internal zero set is one embedded analytic curve plus locally isolated points. For any finite chamber selection whose entrances connect it to the measured exterior, Theorem 66 checks the zero-set geometry and uses at most \(q-1\) further comparisons of normal derivatives, where \(q\) counts material components. Both tests allow rough walls. [First crossing and full chamber selection](finite_list.pdf#page=94)

Theorem 16 bounds \((L-1)Q\) for \(L\) distinct connected candidates using the volumes and total-field norms of the regions hidden from their common exterior. Here \(Q\) is the scattered power of the one measured wave. Corollary 17 charges successive comparisons to a single surviving candidate. A second connected candidate costs at least \(1/2\) in the normalized field norm, and a third costs at least \(5/6\). The bounds include crossing walls. For disconnected candidates the count records how many share an entire material component. Corollaries 10 and 11 also constrain a finite list of possible chambers using the half-space tangents of a smooth wall. [Optical list bounds](finite_list.pdf#page=21) · [Counting smooth choices of chambers](finite_list.pdf#page=10)

Section 8 compares two candidates by integrating the absolute normal derivative over the walls of the material components that differ. It also defines a source measure from the common unbounded field. If each candidate wall component carries more of this measure than the candidate misses altogether, the full smooth list has at most two members. The only possible second choice is one detached component on which the smaller obstacle’s field has zero boundary trace. The criterion applies to disconnected obstacles. [Wall comparison and two-member bound](finite_list.pdf#page=24) · [Criterion from the measured exterior](finite_list.pdf#page=26)

For every attainable datum, Corollary 26 specifies a path with at most \(b+1\) possible first material components, where \(b\) bounds the number of bounded nonzero chambers. Even if both field gradients vanish at the terminal point, it accounts for at most one component. Corollary 27 tests the chambers reached by continuing across measured zero walls. One incompatible pair of these chambers excludes every strictly nested pair of obstacles. An odd cycle of incompatibilities leaves at most one connected candidate. For a strictly nested chain, the innermost field must also account twice for the absolute normal derivative on every intermediate wall. [First contacts and incompatible chambers](finite_list.pdf#page=33) · [Strict enclosures](finite_list.pdf#page=29)

For any matching outer solid \(W\), Theorem 29 gives a greatest variational match strictly inside it whenever such a match exists. If \(W\) is smooth and connected, this one solid contains every proper smooth match inside \(W\), including disconnected ones. Corollary 30 bounds that shorter list using the chamber count, volume, and Dirichlet spectrum of the inner solid. When its remaining chamber count is zero, it is the only possible second candidate and qualifies exactly when its wall has the required regularity. [Largest inner match and list bound](finite_list.pdf#page=35)

Theorem 31 determines the minimum number of material components a matching obstacle inside a verified solid must have. For a solid with finitely many components, count each one whose source in the full configuration contributes a nonzero far-field pattern or which contains a required material point. Keeping just those components attains the minimum. In particular, if two components of the greatest inner match make nonzero contributions, there is no connected rival strictly inside the original wall. [Component count and the test for a connected rival](finite_list.pdf#page=37)

If no variational match lies strictly inside a verified outer obstacle, two points of its wall meet every smooth match contained in it. At regular crossings from the common exterior, Corollary 35 turns joint incompatibility of any number of outgoing chambers into a bound of two connected candidates. If every pair of these chambers can coexist but the whole collection cannot, every smooth candidate shares one whole material component and at most one connected candidate remains. [Two-point wall theorem](finite_list.pdf#page=41) · [Connected list bound](finite_list.pdf#page=42)

Theorem 36 counts every pair of distinct connected candidates against their bounded chamber walls. For a list of length \(L\), the sum of the native chamber source variations is at least \(L(L-1)a_F(H_F)\), where \(a_F(H_F)\) is the least source mass on the hidden region that reproduces the measured pattern. Corollary 37 gives an absolute test for a strictly nested pair. In three dimensions, every shifted family of concentric spheres centered anywhere in the outer solid must carry more than one unit of the specified weighted total-field amplitude in the shell. Applied to all bounded chambers of a verified inner candidate, the same quantity bounds how many distinct connected matches can strictly enclose it. [All-pairs bound](finite_list.pdf#page=43) · [Spherical test for a second wall](finite_list.pdf#page=45)

Theorem 40 recovers the entire admissible list by descending from the greatest variational match determined by the datum. At a nonsmooth wall, two limiting exterior-ball normals give two smaller searches. In the plane, one mark on each of two wall arcs suffices. In general dimension, choosing a child can require recognizing recurrence along an entire sequence of marks. The tree has finite depth bounded by the remaining chamber count. [Reconstruction of the finite list](finite_list.pdf#page=49)

Theorem 41 proves that at any exposed contact of a family on the list, one direction points strictly into the fluid of every obstacle that meets there. Their common exterior consequently has a Lipschitz boundary. With two candidates, exposed crossings form edges of constant rational opening angle. An irrational dihedral angle on the greatest strictly inner match excludes every smooth rival beneath a connected admissible outer obstacle. If an upper solid with one remaining chamber has a non-Lipschitz wall, it contains at most one admissible match. [Common-exterior theorem](finite_list.pdf#page=51) · [Geometric tests for a second candidate](finite_list.pdf#page=53)

Theorem 43 counts the connected candidates that strictly enclose one verified obstacle. Two incomparable enclosures need at least three bounded chambers of the inner field. In the plane, three pairwise incomparable enclosures with no triple intersection need at least seven. Theorem 44 applies to a planar connected list even without a common inner candidate. Every separate arc of the outer boundary cleared by removing one member requires a separate chamber. If two candidates switch ownership of the common outer wall four times, each must have at least two intervening chambers. [Crossing enclosures](finite_list.pdf#page=53) · [Counting exposed arcs](finite_list.pdf#page=55)

For nested candidates the strict Dirichlet counts of their interiors bound how many modes the intervening chambers can carry. Theorem 45 computes a chamber's strict count from the amplitude and current of the inner field. Theorem 46 gives an additional test on a proposed shell even if its eigenvalue already has the required multiplicity. In the plane Theorem 47 shows that a bounded chamber of a connected smooth candidate forces an isolated zero with nonzero winding somewhere in its exterior. [Spectral test](finite_list.pdf#page=57) · [Quadrature test](finite_list.pdf#page=58) · [Planar vortex theorem](finite_list.pdf#page=60)

Theorem 48 bounds all admissible candidates inside a verified connected planar obstacle from its outer normal derivative and interior Dirichlet spectrum. If one real projection of that derivative alternates sign at eight cyclically ordered wall points, a proper inner candidate requires at least six eigenvalues strictly below the squared wavenumber. Two different inner candidates require at least nine. Inner candidates may be disconnected. The area estimate uses a uniform positive gap above the sum of the nodal-domain ball volumes. In every dimension Corollary 50 gives a product formula for the lower list of a disconnected obstacle and a separate spectral bound on each component’s replacements. Corollary 51 rules out a pair of incomparable candidates at small hidden volume if their two continued fields on the mismatched joint-fluid pockets lie together in a closed real half-space through zero in four dimensions. [Outer wall and inner list](finite_list.pdf#page=62) · [Component formula](finite_list.pdf#page=63) · [Volume test for incomparable candidates](finite_list.pdf#page=66)

Theorem 52 splits the full list into independent scattering problems on the components of the greatest matching solid determined by the datum. On a component with zero far-field contribution, every allowable addition is bounded by a zero wall of a single known field. This also identifies a specific way a list can have exactly two members. Removing components with zero far-field contribution either pairs one obstacle with a single detached addition or leaves two distinct obstacles whose components all radiate. [Component tests and two-member lists](finite_list.pdf#page=67)

Theorem 53 gives a minimum volume of overlap for two distinct hidden chambers when their enclosure has sixth Dirichlet eigenvalue above \(k^2\). In that overlap the measured field must admit two different real spans of its continued quadratures. If the region permitting two such spans is smaller than the bound, there is at most one proper match inside the verified outer solid. When the outer solid itself fails the wall regularity requirement, this gives uniqueness among admissible matches inside it. Corollary 54 counts incompatible choices of wall patches even for disconnected candidates. [Minimum overlap](finite_list.pdf#page=69) · [Counting wall choices](finite_list.pdf#page=70)

Theorem 55 constructs a flow from the one measured field. Almost every launch from any chosen far-field patch reaches every candidate on a single finite trajectory. Distinct connected obstacles give distinct first contacts. Theorem 56 counts those contacts in order. Between two contacts a real quadrature and a real test solution accumulate at least a half-turn of relative phase in one bounded chamber. A directional derivative of the physical field gives a further test for a nested pair. The weighted area where that derivative vanishes between the two walls must exceed a threshold computed on either wall. These tests apply at the prescribed frequency even when the enclosing solid has many Dirichlet modes. [Simultaneous first contacts](finite_list.pdf#page=72) · [Counting the half-turns](finite_list.pdf#page=73)

For compact solids equal to the closure of their interiors, the same datum leaves at most countably many candidates with connected exterior, with no smoothness assumption. Any ambiguity in this class already gives two realizations whose fluid regions differ by one bounded chamber adjacent to the unbounded one. Section 5 gives an exact test for joining those two fields. When the volume bound permits only one adjacent chamber, a single failed matching identity proves uniqueness for the entire list. [Counting by continuation and the first-crossing test](finite_list.pdf#page=8)

A single connected analytic interface already matches once the continued field passes the bounded Dirichlet chamber test. A separate test compares its regular expansion about a fluid point with the outgoing expansion from infinity. Where their radii overlap, every intermediate sphere must have at least three distinct fluid pieces. [Interface criterion](scratchpad/analytic-interfaces-and-polar-remainders-at-a-first-crossing.md) · [Continuation radii](scratchpad/terminal-spheres-of-a-single-wave-first-chamber.md)

For the Dini class and for planar Lipschitz walls with a tangent everywhere, a list of length \(L\) forces at least \(\lceil\log_2 L\rceil\) bounded chambers of the nonzero total field in one inclusion-minimal candidate. Among \(L_c\) connected candidates one has at least \(L_c-1\) chambers. For arbitrary Lipschitz walls in a fixed ball with common chart radius and slope, \(\log_2 L=O((1+k)^{n-1})\) uniformly in the pattern. [Counting candidates containing a fixed member](scratchpad/native-chambers-count-individually-insertable-walls.md)

A second candidate requires a hidden chamber of diameter greater than \(7.47/k\) in the plane. In every dimension it also requires a positive volume where the scattered amplitude exceeds the incident amplitude. An explicit lower bound for that volume and the required separation of opposite field extrema each give a uniqueness test. Low energy in the phase gradient also raises the minimum volume of an ambiguity chamber. [Diameter certificate](scratchpad/diameter-of-a-single-wave-ambiguity-chamber.md) · [Amplitude estimate](scratchpad/opposed-phase-volume-at-unit-scattered-amplitude.md) · [Separation of extrema](scratchpad/half-wavelength-separation-of-measured-extrema.md) · [Phase-energy estimate](scratchpad/phase-energy-below-three-resonant-ball-volumes.md)

There are smooth planar sound-soft walls with **any prescribed finite set
of nonanalytic points** that one prescribed wave determines at every
positive frequency, even against disconnected rivals. Such walls can
approximate any smooth Jordan wall while keeping all its derivatives at
the marked points. The proof handles curves where the true wall and the
continuation barrier touch.
[Tangent-circle construction and interpolation](scratchpad/tangent-circles-and-a-single-nonanalytic-wall-point.md)

**One prescribed wave determines every planar sound-soft Lipschitz Jordan
obstacle whose boundary contains no real-analytic open arc.**
This holds at every positive frequency and every
incidence, against every bounded regular closed sound-soft rival with
connected exterior, including disconnected and fully analytic rivals.
The proof excludes all exterior zero arcs of the measured complex field.
[Lipschitz theorem](scratchpad/one-wave-for-lipschitz-jordan-walls-without-analytic-arcs.md) · [Global proof and literature comparison](scratchpad/one-wave-determines-a-planar-wall-with-no-analytic-arc.md) · [Physical-edge proof for differentiable walls](scratchpad/mixed-characteristic-zeros-force-an-analytic-physical-edge.md)

In the plane, one prescribed traveling wave at every positive frequency
determines each analytic wall in the following class among **all** bounded
sound-soft \(C^2\) rivals with connected exterior, including disconnected
rivals. Surround a filled analytic Jordan region by a bounded Jordan curve
whose annular conformal map has a natural boundary at every point of its
outer circle. Use as the wall the curve on which the harmonic measure of
the outer boundary is \(1/2\). The inner and outer curves may both be
unknown. This includes strictly nested walls with the same continuation
barrier and explicit families approximating any smooth planar Jordan wall
in any prescribed finite smoothness norm.
[Proof against unrestricted rivals](scratchpad/a-natural-core-excludes-unrestricted-zero-arcs.md) · [Explicit perturbations](scratchpad/physical-natural-boundary-determines-the-analytic-wall.md#explicit-examples-and-finite-arrays)

Fix any ellipsoid and any finite frequency ceiling \(M\). If a \(C^2\)
wall is a sufficiently small normal displacement of the ellipsoid and
has even one nonanalytic point, **each single prescribed plane wave**
at any \(0<k\le M\) identifies it among all admissible sound-soft rivals,
including disconnected ones. Only the maximum displacement must be
small. The true obstacle can be nonconvex, with arbitrarily large slopes
and curvature. The displacement tolerance depends on the ellipsoid and
\(M\) and is not quantified.
[Bounded-band proof](scratchpad/finite-regularity-near-ellipsoids.md#bounded-band-uniqueness-with-only-a-bound-on-wall-displacement)

Near any fixed ellipsoid in any dimension, one prescribed plane wave
identifies a smooth sound-soft obstacle among all connected \(C^2\)
rivals at every positive frequency if it has a nonanalytic wall point
strictly facing the incident wave by a fixed margin. In the plane, three
such marks with normals \(120^\circ\) apart cover all incidence directions.
Every matching disconnected rival must keep the entire original obstacle
as a component. With one nonanalytic point anywhere on the wall, the
\(n+1\) prescribed directions of a regular simplex identify the obstacle
even among disconnected rivals.
[Near-ellipsoid theorem](scratchpad/one-prescribed-wave-near-any-ellipsoid.md) · [Finite differentiability and explicit examples in every dimension](scratchpad/finite-regularity-near-ellipsoids.md) · [Explicit planar examples](scratchpad/three-marked-normals-near-a-disk.md)

For a planar array with \(s\) separated components, each may have a
Lipschitz boundary with no analytic arc or an analytic midpoint
wall of the class above. At a fixed frequency any
\(\lceil s/2\rceil\) waves on distinct unoriented axes determine
the array among all admissible rivals. In particular one prescribed wave
works for two components. The analytic components have
disjoint closed outer collars, also disjoint from the other components.
[Wave count and proof](scratchpad/a-square-monodromy-matrix-for-natural-core-arrays.md) · [Lipschitz extension](scratchpad/one-wave-for-lipschitz-jordan-walls-without-analytic-arcs.md)

The same data identify a class of planar arrays mixing such smooth
components with analytic components described by conformal disk maps.
The far field determines where the physical field first fails to
continue. Within this class that set recovers each wall. Outside the
class, strictly nested analytic obstacles can have exactly the same set
at every wave. For walls obtained as harmonic-measure midpoints of
annuli with a natural outer boundary, the real and imaginary parts
of one complex measurement distinguish even walls sharing exactly the
same set.
[Analytic wall reconstruction](scratchpad/physical-natural-boundary-determines-the-analytic-wall.md) · [Nested examples with identical continuation sets](scratchpad/distinct-analytic-walls-with-the-same-physical-core.md) · [One-wave separation of annular midpoint walls](scratchpad/two-schwarz-graphs-at-a-shared-physical-core.md)

Adding a disjoint planar component to any obstacle can preserve a
prescribed wave only if the interior Riemann map of the added component
admits two different analytic continuations at the same point of its
unit circle. This excludes maps with a full circular natural boundary
as well as single-valued meromorphic maps.
[Proof using the physical field inside the detached component](scratchpad/a-detached-zero-wall-forces-monodromy-of-its-riemann-map.md)

In the plane, one prescribed traveling wave at any positive frequency
identifies a convex sound-soft obstacle known to be bounded by finitely
many straight segments and circular arcs. Any mixture and any joins are
allowed. The number of pieces, their radii, and the obstacle's position
are all unknown.
[Proof for arbitrary line and circle walls](scratchpad/one-wave-for-all-convex-line-and-circle-walls.md)

For each fixed planar convex body, an open dense set of convex rivals
is separated from it by every single wave. This persists under small
Hausdorff perturbations of both bodies. For any fixed finite list of
distinct planar \(C^1\) convex bodies, one finite set of exceptional
directions suffices for all positive frequencies. A strictly nested
convex pair with corners also has only finitely many possible matching
frequency-direction pairs.
[Uniform separation and fixed-body theorem](scratchpad/hausdorff-neighborhoods-separated-by-one-wave-at-all-frequencies.md)

Finitely many isolated nonanalytic wall points suffice for a deterministic
selection rule on the full sound-soft one-wave list. The proof allows
disconnected and nonconvex obstacles of arbitrary size.
[Geometric selection rules](scratchpad/finite-ellipsoid-contacts-order-connected-candidates.md)

Through every smooth obstacle there is an inward deformation whose
sufficiently small nonzero parameters all give one-wave uniqueness
at every frequency and incidence. The deformation can preserve the
obstacle's minimum-volume enclosing ellipsoid.
[Proof and rival regularity](scratchpad/isolated-marks-and-singleton-one-wave-lists.md)

In the plane, one wave identifies every sound-soft reference contained in
a disk with \(kR<0.92\) among all admissible sound-soft rivals.
[Small-reference proof](scratchpad/quantitative-trace.md). Reproduce its exact rational certificate with
`python3 -I scratchpad/quantitative_m2_cert.py` (standard library only).

For a quick check with no third-party dependencies, run
`python3 -I scratchpad/experiment.py` from the repository root.
For the experiments that use NumPy and SciPy, install the pinned
dependencies with `python3 -m pip install -r requirements.txt` in a
Python 3.10 virtual environment.
