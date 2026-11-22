# Boundary work detects material on a test surface

## Measurement and occupancy

Fix one incident traveling plane wave at one positive wavenumber \(k\), and use its full complex far field. Rellich uniqueness determines the exterior total-field germ. Let \(H\) be a bounded connected smooth test domain. Suppose a measured continuation \(U\) exists in a collar of \(\partial H\). Write its real phases as \(U_1,U_2\), their Dirichlet data as \(f_i\), and their **outward from \(H\)** normal derivatives as \(g_i\). Assume \(\lambda_1(H)>k^2\). Let \(\Lambda_H\) be the empty interior Dirichlet-to-Neumann map at \(k\). Set
\[
 Z_i=g_i-\Lambda_H f_i,\qquad
 M_{ij}=\tfrac12(\langle f_i,Z_j\rangle+\langle f_j,Z_i\rangle),
 \qquad E(H)=\operatorname{tr}M .
\]
All quantities use the original wave. A candidate \(K\) is a closed sound-soft solid with connected exterior. For the test assume that whenever \(K\) misses \(\partial H\), the measured collar branch agrees there with the candidate's physical field on the whole boundary. This is automatic for a single-valued continuation on the whole complement of a closed set of zero Sobolev capacity disjoint from the test surface: removal of such a set preserves connectedness of an open connected fluid. One proof is that zero-capacity sets are removable for locally bounded \(H^1\) functions of zero gradient; a locally constant indicator of a separated component would extend and have zero gradient on the connected fluid. More generally one can verify common exterior access for each tested candidate. Choosing an arbitrary path that may run through a candidate does not give this hypothesis.

**Surface test.** A compatible candidate missing \(\partial H\) either misses \(H\), giving \(Z_1=Z_2=0\), or has \(M\) positive definite. Thus a negative eigenvalue forces *every* compatible solid to meet \(\partial H\). If at least one \(Z_i\ne0\), even a zero least eigenvalue suffices. The point found can lie in the interior of the solid.

Indeed take any real combination \(u\) of the phases and extend the candidate's physical field by zero in its solid inside \(H\). The result \(w\in H^1(H)\) has the measured trace. Integration by parts in the fluid gives \(q_H(w)=\langle f,g\rangle\), where \(q_H(w)=\int_H(|\nabla w|^2-k^2|w|^2)\). If \(v\) is the empty lift of \(f\), the quadratic defect is exactly \(q_H(w-v)\), positive unless \(w=v\). If \(H\) contains any material, it contains open material, so equality forces the empty Helmholtz solution \(v\) to vanish on an open set, hence on connected \(H\). The candidate then has zero real phase in the free collar, contradicting unique continuation to the incident traveling plane plus decaying scattered field. A nonzero real linear combination of \(\cos(kd\cdot x),\sin(kd\cdot x)\) does not decay there. When \(H\) is disconnected the strict argument applies on a component containing material and a physical free collar. A solid containing a test boundary already satisfies the conclusion.

## An exact criterion for singular growth

Let \(S\Subset Q\) be compact. Let \(U\) be single-valued Helmholtz on \(Q\setminus S\) and smooth near the smooth outer boundary, with \(\lambda_1(Q)>k^2\). Take smooth nested neighborhoods \(H_j\) strictly inside \(Q\) with \(\bar H_{j+1}\subset H_j\) and \(\bigcap_j\bar H_j=S\). Glue \(U\) on \(Q\setminus H_j\) to its empty lift on \(H_j\), calling the result \(v_j\); write \(v_0\) for the empty lift in \(Q\). Green's identity on \(Q\setminus\bar H_j\) gives
\[
 E(H_j)=E(Q)-q_Q(v_j-v_0).
\]
Here the complex energy is the sum of both real energies. The affine constraint sets fixing \(U\) outside each \(H_j\) are nested and closed. Each \(v_j-v_0\) is the unique smallest-norm member of the translated set in \(H^1_0(Q)\) with norm squared \(q_Q\), equivalent to the usual norm by the spectral gap. For \(i<j\), orthogonality gives \(q_Q(v_j-v_i)=q_Q(v_j-v_0)-q_Q(v_i-v_0)\). Hence \(E(H_j)\) decreases to a finite limit exactly when \(U\) has an \(H^1(Q)\) extension. In the finite case \(v_j\) converges strongly to the minimum-energy extension. Otherwise \(E(H_j)\to-\infty\). The same identities for each real combination give matrix monotonicity in the quadratic form sense.

For a zero-capacity \(S\), a weak \(H^1\) extension necessarily solves Helmholtz throughout \(Q\), by density of smooth tests off \(S\) and elliptic regularity. Every nonremovable polar singularity therefore gives *negative measured energy on every sufficiently small enclosing surface in any given nested exhaustion*. This permits poles of any order and sets of nonisolated singularities. A zero-capacity set also has zero volume, so in an arbitrarily shaped thin neighborhood of a bounded such set the first Dirichlet eigenvalue eventually exceeds any fixed \(k^2\) by Faber–Krahn. The argument then starts inside that neighborhood. Positive-capacity sources can have finite \(H^1\) energy even with a nonremovable conormal jump; trace-energy divergence alone does not detect all sources.

## Radius and capacity from one germ

For concentric balls about \(p\) and an isolated nonremovable singularity there, consider radii in \((0,R)\) where the entire punctured ball carries this single-valued germ, its choice agrees with a free candidate collar as above, and \(\lambda_1(B_R)>k^2\). The data define \(r_*=\sup\{r<R:E(B_r)<0\}\). The preceding argument gives \(r_*>0\), and every consistent solid attains **every** radius in \((0,r_*)\), even if the solid is disconnected. Compactness includes both endpoints. A planar solid obeys \(\mathrm{cap}_{\log}K\ge r_*/4\), by the transfinite-diameter formula, the fact that \(x\mapsto|x-p|\) is 1-Lipschitz, and the capacity of a closed interval of length \(r_*\). If all candidates are known to lie in a recovered smooth connected largest obstacle \(L\) and \(r_*=\max_{x\in L}|x-p|\), each candidate touches its outer wall. The contact criterion for nested smooth soft solids then yields equality (see [largest reconstruction](soft-largest-reconstruction-discrete-frequencies.md)). In general \(r_*\) need not reach that outer wall. In particular an interval of distances is insufficient for a volume lower bound without more information.

## Check against the same physical wave on both sides of a sphere

Take the soft ball of radius \(a\) in three dimensions. Spherical separation of the traveling plane gives radial factors \(j_\ell(kr)-j_\ell(ka)h_\ell^{(1)}(kr)/h_\ell^{(1)}(ka)\) with squared angular weights \(4\pi(2\ell+1)\). This single-valued field continues to every positive radius; the ascending Bessel series gives locally uniform convergence with derivatives on annuli. The empty ball lift has logarithmic derivative \(k j_\ell'(kr)/j_\ell(kr)\). Substitution, using the spherical Wronskian, gives
\[
 E(B_r)=\frac{4\pi}{k}\sum_{\ell=0}^\infty (2\ell+1)
 \frac{j_\ell(ka)^2}{|h_\ell^{(1)}(ka)|^2}
 \left(\frac{y_\ell(kr)}{j_\ell(kr)}-\frac{y_\ell(ka)}{j_\ell(ka)}\right).
\]
For \(0<ka,kr<\pi\), all \(j_\ell\) are positive in the interval, and \((y_\ell/j_\ell)'=1/(z^2 j_\ell^2)>0\). Every summand has the sign of \(r-a\). The measured energy has its unique zero at the physical radius. This gives a sharp occupied-radius test without supplying the radius in advance. At \(k=1,a=2\), direct boundary work and the reduced formula separately gave \(-262.86137285,-19.68646706,0,14.29488695,39.18499028\) at radii \(1.2,1.8,2,2.2,2.6\). At \(a=1,r=3.15>\pi\) the test instead gives \(-1043.09266068\) on a genuinely free outer sphere. This physical countertest rules out using the subcritical conclusion across an unchecked reference resonance. [Reproducible calculation](soft-inward-energy-sphere.py)

**What worked.** Subcritical boundary work detects material on a prescribed surface. Singular energy divergence and strict two-phase positivity turn it into a family of deterministic interior probes. The ball makes the outermost forced radius sharp. For higher-index guards with comparison information, see [operator guards](buried-soft-operator-guards.md).

**What remains.** The field may have several continuations or a finite-energy singular carrier. A negative radius test usually forces an occupied point without identifying a boundary component. Unsigned tests on an arbitrary high-index surface and zero extensions of sound-hard fields both fail.
