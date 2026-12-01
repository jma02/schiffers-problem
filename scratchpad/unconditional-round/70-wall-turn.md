# Scattered-wave access to all enclosing walls and the phase turn between them

Fix one planar sound-soft experiment, with unit incident plane \(p=e^{ikd\cdot x}\), total \(U=p+w\), and scattered far field \(w(r,\theta)=r^{-1/2}e^{ikr}(F(\theta)+O(r^{-1}))\). The walls are compact embedded \(C^2\) curves and the native exterior is connected. The full column determines the outgoing germ \(w\) outside a ball. Let \(L\) be the number of real analytic common-zero arcs of this *scattered* germ going to infinity, counting ends. Isolated zeros are omitted.

**Every candidate has at least \(1+L/2\) distinct material components.** The number \(L\) is finite and even. If a connected candidate exists, the scattered field has one unbounded nonzero component. It contains the native wall collar, the tail of the forward ray, and every sufficiently distant nonzero point. Every strictly enclosing connected matching wall is contained in this same component of the smaller candidate's scattered wave. Thus the scattered phase can be followed from the forward ray to every such wall without passing through a scattered zero. The phase can depend on the chosen path.

## How many zero arcs can reach one angular direction?

The analytic far field cannot vanish identically, since that would leave the nowhere-zero incident plane on a soft wall. Let \(F(\theta_0+s)=c s^m+O(s^{m+1})\), \(c\ne0\), at one of its finitely many angular zeros. There is a fixed angular interval about \(\theta_0\) where, on each sufficiently large circle, \(w\) has **no real zero for even \(m\)** and **at most one for odd \(m\)**. For odd \(m\) all possible zeros lie on a single real analytic graph over the radial variable. On this graph the field either vanishes identically or only at isolated radii.

Put \(A(r,\theta)=\sqrt r e^{-ikr}w(r,\theta)\). Its expansion \(A\sim\sum_{j\ge0}r^{-j}F_j\) is valid to every finite order with uniform angular derivatives, by the Green layer on a fixed enclosing circle and the differentiated Hankel expansions on the compact source circle. The same expansion can be radially differentiated. Substitution in Helmholtz gives
\[
 F_0=F,\qquad 2ik(j+1)F_{j+1}=[\partial_\theta^2+(j+1/2)^2]F_j .
\]
Thus for \(t=\sqrt r(\theta-\theta_0)\), uniformly in \(C^1\) on each bounded real \(t\)-interval,
\[
 r^{m/2} A(r,\theta_0+t/\sqrt r)\longrightarrow
 cH_m(t),\qquad H_m(t)=\exp[(2ik)^{-1}\partial_t^2]t^m .
\]
Only the finite polynomial exponential is used. With \(a^2=i/k\) one has \(H_m(t)=a^m\operatorname{He}_m(t/a)\) by the probabilists' Hermite generating function. Its nonzero roots lie on the line of angle \(\pi/4\), since Hermite roots are real and simple. Zero itself occurs only for odd \(m\) and is then simple. [Hankel expansions with derivatives](https://dlmf.nist.gov/10.17) · [Hermite generating functions](https://dlmf.nist.gov/18.12) · [Zeros of orthogonal polynomials](https://dlmf.nist.gov/18.2.vi)

For completeness there are no roots in the intermediate sector \(T/\sqrt r\le|s|\le\epsilon\) for \(T\) large and \(\epsilon\) small. Here \(|F|\ge |c||s|^m/2\) and \(F_j=O(|s|^{\max(m-2j,0)})\). Relative to \(|s|^m\), terms with \(1\le j\le m/2\) are \(O(T^{-2j})\), and for each fixed \(j>m/2\) the relative bound is \(O(r^{m/2-j}T^{-m})\). Take the expansion past \(m/2\) to handle its remainder. In the bounded \(t\)-range use the polynomial limit. Near its simple real zero for odd \(m\), project the normalized complex function onto the real direction \(cH_m'(0)\). Its derivative has one strict sign there, and its two end values have opposite signs. Its unique real zero depends real analytically on \(r\) for \(r\) sufficiently large by the implicit function theorem. The orthogonal projection restricted to this graph is real analytic in \(r\), giving the asserted alternatives. In particular two distinct unbounded branches cannot escape along the same zero direction. The conclusion permits a sequence of isolated complex zeros going to infinity.

There is also a finite angular-jet test and an asymptote. Write \(F(\theta_0+s)=c s^m+b s^{m+1}+O(s^{m+2})\) with \(m=2j+1\). The normalized far expansion on bounded \(t\) has error \(O(r^{-1/2})\) relative to its leading polynomial, by the same finite Taylor expansion. Its projected zero thus satisfies \(t=O(r^{-1/2})\), or \(s=x/r\) with bounded \(x\). At this scale the first two surviving terms give, uniformly for bounded real \(x\),
\[
 r^{j+1}A(r,\theta_0+x/r)
 =\frac{m!c}{(2ik)^j j!}\left(x-\frac{i b}{kc}\right)+O(r^{-1}).
\]
Indeed \(F_j\) supplies the term with \(F^{(m-1)}(x/r)\), and \(F_{j+1}\) the one with \(F^{(m+1)}(0)\). Lower derivatives enter only in the remainder. Any sequence of real zeros going out this direction requires \(\Re(b/c)=0\). Its signed transverse offset from the radial line tends to \(-\Im(b/c)/k\). Thus nonvanishing of the coefficient of \(s^{2m+1}\) in the **measured intensity** \(|F(\theta_0+s)|^2\) rules out even isolated far zeros at this direction. If every odd angular null passes this exclusion then \(w\) is zero-free outside a ball for every candidate.

## Which native components supply the measured radiated power?

On each connected component \(B\) of \(\{w\ne0\}\) in the native fluid let \(I_B\) be the material components whose exterior collars belong to \(B\). Each collar is zero-free because \(w=-p\) along the entire compact wall. Let \(S_B\) consist of the directions with \(F(\theta)\ne0\) whose radial tail lies in \(B\). On every open angular interval complementary to the zeros of \(F\), all its ray tails lie in the same \(B\), by uniform far expansion on compact subintervals. Write \(q=\partial_\nu U\) with normal out of the solid. Then
\[
 \sum_{j\in I_B}-\Im\!\int_{\partial K_j}\bar p q\,ds
       =k\int_{S_B}|F(\theta)|^2\,d\theta .                         \tag{1}
\]
Indeed \(J=\Im(\bar w\nabla w)\) has zero divergence, and \(J\mathbf1_B\) still has zero distributional divergence in the native fluid. In a compactly supported test, truncate on \(B\) below \(|w|=\epsilon\) and then let \(\epsilon\downarrow0\). The transition error is bounded by a constant times \(\int_{B\cap\{0<|w|<2\epsilon\}}|\nabla w|^2\), which tends to zero. Apply the divergence identity between the native walls and a large circle, using radial cutoffs if needed. On each contributing wall \(J\cdot\nu=k d\cdot\nu-\Im(\bar p q)\), and the first term integrates to zero. On the circle \(rJ_r\to k|F|^2\) uniformly. The indicators of \(B\) have their indicated eventual values along all rays with \(F\ne0\), yielding (1) by dominated convergence along regular radii. Distinct components carrying positive angular power must therefore touch different native material components.

Every unbounded \(B\) carries positive angular power. Indeed at a large radius every point of \(B\) near a zero direction can follow that same circle, avoiding its at most one zero in the interval, to one of the interval's fixed endpoints where \(F\ne0\). The remainder of the circle is contained in fixed angular arcs with \(F\ne0\). Finitely many intervals suffice. An unbounded component thus contains a ray tail and an open angular sector. With a connected native solid all such components are the one attached to its exterior collar. Every nonzero point outside a sufficiently large circle is in a component with such a tail. The forward ray qualifies because \(F(d)\ne0\) by the optical theorem and nontransparency. For any connected matching outer candidate, apply this argument in its own exterior, where its scattered wave agrees with the smaller candidate's there. Its wall and its two-sided thin collar in the smaller fluid are in that same forward component.

To count the sectors combinatorially, extend \(w\) continuously by \(-p\) inside the material, so no additional zeros appear. In each compact free region the one-dimensional part of its common zero set is a finite analytic graph locally. At a zero, any nontrivial real quadrature has finitely many regular analytic nodal branches with distinct tangents, from the simple angular roots of the leading homogeneous harmonic in signed polar coordinates. A branch carrying the other phase on a half-arc carries it on both halves by analyticity. Hence every graph vertex has even valence. Either real quadrature of a nonzero purely outgoing wave is nontrivial by Rellich (a constant-phase outgoing wave has zero net flux). The material collars have no zeros. The far angular argument completes the graph at the point at infinity with precisely \(L\) incident half-edges. In the complement, locally finite isolated zeros in the physical plane do not split open path components. [Planar nodal expansion](../../Schiffer_Ansh/scratchpad/nodal-marker-regularity.md)

For \(L>0\) retain the connected graph containing infinity on the compactified sphere. The valence at infinity is even by the finite graph degree sum. If deletion of that vertex and its incident edges leaves \(b\) components, each attaches by an even positive number of half-edges by the same parity inside that component. Insert a midpoint on each loop edge at infinity. Thus \(b\le L/2\). Euler's formula before and after deletion shows that \(L-b+1\) distinct faces meet infinity, since deletion merges all incident faces into one, with no change in the others. Each such face contains an angular sector of positive measured power because distinct ends have distinct directions. The remaining bounded pieces of the nodal graph cannot join faces, and the material does not join two faces. Formula (1) requires at least \(L-b+1\ge1+L/2\) material components. This also explains why the scattered germ of a connected candidate has no common nodal branch running to infinity.

## The relative phase across two complete matching walls

Let \(C\) now be the annulus between strictly nested connected matching candidates. Use the smaller native field throughout it, and put \(V=U/p\), so \(V=0\) on both walls. Choose \(\lambda\ne0\), put \(Z=U-\lambda p\), \(\rho=|V-\lambda|=|Z|\), and \(J_\lambda=\Im(\bar Z\nabla Z)\). The choice \(\lambda=1\) gives the scattered wave. If \(Q=\int_{\partial K}\bar p q\,ds\), Green's identity shows the outer wall has the same charge. Hence the flux of \(J_\lambda\) through either wall, using the normal out of its solid, is
\[
 P_\lambda=-\Im(\bar\lambda Q),\qquad P_1=k\|F\|_2^2>0.
\]
On each wall the normal derivative of the relative phase \(\arg(V-\lambda)\) is \(-\Im(\bar p q/\lambda)\). Where \(V\ne\lambda\), write \(\eta=d\arg(V-\lambda)\) and identify it with its Euclidean gradient when taking norms.

If the shift is zero-free in \(\bar C\), the relative phase lifts to a real function because the inner wall generates the annulus and has constant phase. The lift changes by \(2\pi m\) between the walls for an integer \(m\). This is a turn on a connecting path. The ordinary conormal degrees count turns along a wall. For \(h\) solving \(\operatorname{div}(\rho^2\nabla h)=0\) with values 0 on the inner wall and 1 on the outer, set \(c=\int_C\rho^2|\nabla h|^2>0\). Exactly,
\[
 P_\lambda=2\pi m c+k\int_C\rho^2 d\cdot\nabla h,
 \qquad
 \int_C(\rho^2|\eta|^2-|\nabla\rho|^2)=4\pi mP_\lambda .          \tag{2}
\]
For the first identity integrate \(J_\lambda\cdot\nabla h\), with the phase of \(Z\) equal to \(kd\cdot x+\arg(V-\lambda)\). Replace the relative phase by its interpolant \(2\pi m h\) plus its inner constant by the weak equation for \(h\). For the second, Green's identity gives \(\int_C |\nabla Z|^2=k^2\int_C|Z|^2\): on its two walls \(Z=-\lambda p\), and the nonzero part of the real boundary pairing cancels by equality of the charges. Expand \(|\nabla Z|^2=|\nabla\rho|^2+\rho^2|kd+\eta|^2\). It follows that the left energy difference in (2) equals \(2\int_C J_\lambda\cdot\eta\). Integrating this last quantity using the two constant traces gives the result. The integer may vanish.

There is a budget for a whole strictly nested chain of matching walls. First suppose \(P_\lambda\ne0\) and \(\lambda\) is regular on the closed fluid reporting region between the first and last walls. At most half the number of preimages there can be gaps containing a preimage, because on each such gap the indices sum to zero by the constant boundary map, and regular preimages have indices \(\pm1\). In every remaining gap the second identity of (2) gives
\[
 \#\{i:\ V-\lambda\ne0\text{ throughout }\bar C_i,\ m_i\ne0\}
 \ \le\ \sum_{i:\text{zero-free}}|m_i|
 \ \le\ \frac{1}{4\pi|P_\lambda|}\int_{\cup_i C_i}
             \big|\rho^2|\eta|^2-|\nabla\rho|^2\big| .
\]
This counts all nonzero turns regardless of capacity, using only the smaller native field in the reporting region. The remaining zero-free zero-turn gaps must account for the full measured flux by amplitude variation. More precisely, take the disjoint consecutive shells \(C_i\), all zero-free for the selected shift, and let \(c_i\) be their weighted capacities. For every real constant \(a\),
\[
 \sum_i \frac{\operatorname{dist}(P_\lambda,2\pi c_i\mathbb Z)^2}{c_i}
   \le k^2\sum_i\min_{a_i\in\mathbb R}\int_{C_i}
                           \frac{(\rho^2-a_i)^2}{\rho^2}
   \le k^2\int_{\cup_i C_i}\frac{(\rho^2-a)^2}{\rho^2}.               \tag{3}
\]
The proof subtracts \(a_i\) from \(\rho^2\) in the drift integral of (2), since \(\int_{C_i}\nabla h=0\) by the constant boundary values and closed walls, and applies Cauchy–Schwarz. In fact each \(a_i\) may be any continuous function of \(h_i\), because its primitive has constant values on both closed walls. Thus a zero-turn gap with \(P_\lambda\ne0\) requires variation in \(\rho^2\) that remains after subtracting any conductivity profile depending only on \(h_i\). If the drift bound is strictly smaller than \(|P_\lambda|\) in every zero-free gap, all such gaps are counted by the preceding energy bound. One can use the actual integers \(m_i\) instead of nearest integers on the left. In particular \(|\lambda|>\sup |V|\) on a fixed reporting region guarantees a zero-free shift **with all \(m_i=0\)** at once, by the logarithm of \(1-V/\lambda\). Then all reciprocals \(P_\lambda^2/c_i\) are charged, even when the physical scattered field has zeros. Since \(Q\ne0\), one may choose such a shift with \(P_\lambda\ne0\). For example, a family with \(c_i\le c_*\) can have at most \(k^2c_*\int (\rho^2-a)^2/\rho^2\,/P_\lambda^2\) gaps in that region for this choice. No upper capacity bound is imposed in (3) itself.

Zero-turn gaps also have a count using only the critical points of the smaller field. Suppose \(P_\lambda\ne0\). On both walls the integral of the outward derivative of the relative phase equals \(P_\lambda/|\lambda|^2\), since \(\rho^2=|\lambda|^2\) there and the plane gradient has zero net normal integral. If \(m_i=0\) and the shell is zero-free, subtract the common boundary value from its lift. The lift then has both signs in the shell, by taking a short segment into the shell at a strictly signed derivative on each of its two walls. It attains a positive maximum and a negative minimum in the interior. Each extremum supplies a different compact connected component of the native relative-phase critical set \(\{V\ne\lambda,\ d\arg(V-\lambda)=0\}\). Indeed this analytic set is locally path connected in the fluid by real analytic stratification, and a lift is constant on each connected critical component while inside the shell (join locally by piecewise smooth paths). The nonzero extremal lift level stays in a compact subset of this shell since both boundary values are zero. The component cannot exit and no extremum component serves two gaps. Thus half the number of these compact critical components bounds all zero-turn zero-free gaps. One may count only components containing a local extremum. In particular the large-shift choice gives this bound for *every* nested gap in the reporting region regardless of scattered vortices or wall clearance.

### One forward path bounds the number of nonzero turns in every enclosing chain

For a connected native candidate choose once and for all a path \(\gamma\) from its wall to infinity within the nonzero scattered component, ending along the forward ray. It may use a short transverse segment in the zero-free native collar and a finite piecewise smooth path to the ray. By the access theorem this is always possible. The variation
\[
 T(\gamma)=\int_\gamma |d\arg(w/p)|
\]
is finite. On the compact portion this follows from nonvanishing and the finite path length. On the forward ray \(w/p=r^{-1/2}(F(d)+O(r^{-1}))\) with \(F(d)\ne0\), and its phase derivative is \(O(r^{-2})\) by the differentiated expansion. Consequently every strictly nested chain of connected matching walls above this candidate satisfies
\[
 \sum_{i:\,w\ne0\text{ throughout }\bar C_i}|m_i(1)|
       \ \le\ T(\gamma)/(2\pi).                                      \tag{5}
\]
The same one path works for all chains, independently of the candidate radii and of vortices in other shells. To handle backtracking, let \(t_{i+1}\) be the first contact with wall \(i+1\), and \(s_i\) the last contact with wall \(i\) before \(t_{i+1}\). These intervals are disjoint except possibly for endpoints. The open subpath between the two contacts lies in shell \(i\). There the relative lift advances by precisely \(2\pi m_i(1)\) if the shell is zero-free. Its variation pays for the absolute advance. One may take the infimum over forward paths after applying the bound to each.

Directional choice matters in this test even on a single physical obstacle. Along any nonforward ray with \(F(\theta)\ne0\) the relative-phase derivative tends to \(k(1-d\cdot\theta)>0\). It makes infinitely many full turns where the outgoing amplitude tends to zero. Thus those turns alone cannot mark matching walls. The forward path has a finite budget for their genuine annular turns.

## Isolated scattered vortices and the same energy

At any nonzero regular value \(\lambda\) of the planar map \(V\) on \(C\), the finitely many preimages \(x_j\) are transverse. Write \(\sigma_j=\operatorname{sign}\det DV(x_j)\). Their total index is zero because the boundary values of \(V-\lambda\) are constant. The stream defined by \(d\Psi=J_{\lambda,x}\,dy-J_{\lambda,y}\,dx\) has period \(P_\lambda\) on a counterclockwise generator, so it has values in \(\mathbb R/P_\lambda\mathbb Z\). When \(P_\lambda=0\), use a real stream. The extension of (2) is
\[
 \frac1{4\pi}\int_C(\rho^2|\eta|^2-|\nabla\rho|^2)
       \equiv \sum_j\sigma_j\Psi(x_j)\pmod{P_\lambda\mathbb Z}.       \tag{4}
\]
The additive constant of the stream cancels. Cut the annulus along an inner-to-outer arc avoiding the finitely many preimages, and delete small disks about them. The period of \(\eta\) along this cut is an integer multiple of \(2\pi\), since its two endpoints give the same value \(-\lambda\). With a real stream on the cut domain integrate \(\eta\wedge d\Psi=-d(\Psi\eta)\). The two copies of the cut contribute a multiple of \(2\pi P_\lambda\), the physical walls have zero tangential \(\eta\), and a clockwise hole contributes \(+2\pi\sigma_j\Psi(x_j)\) after the minus sign. Both energy terms are integrable since \(\rho|\eta|\le|\nabla V|\) and \(|\nabla\rho|\le|\nabla V|\). The preceding energy identity gives (4). The test on the actual scattered wave uses \(\lambda=1\) when its zeros are regular. Generic nonzero shifts always have regular preimages, including empty ones.

The common far germ supplies (1) and the number of its unbounded scattered zero arcs. The relative-turn and capacity tests use the candidate's field between the proposed walls. Neither the flux nor ordinary conormal winding forces a nonzero connecting turn for every pair. The unrestricted last connected pair can have \(L=0\), and (2) allows its entire flux to come from the weighted drift. Earlier results count absolute conormal turns, scalar nodal domains and isolated vortices of the *total* field. [Conormal winding and actual one-plane controls](../../Schiffer_Ansh/scratchpad/boundary-winding.md) · [Stationary conormal phases along a chain](../wall-phase-turning-and-isolated-shell-vortices.md) · [Forward charge for two matching walls](51-gauged-condenser.md)
