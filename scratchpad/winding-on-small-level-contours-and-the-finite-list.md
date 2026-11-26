# Two winding contours for every bounded chamber of the measured planar wave

Fix a bounded planar sound-soft \(C^2\) solid \(D\) with connected exterior \(E_D\), one positive frequency \(k\), and one incident direction \(d\). Let \(U=e^{ikd\cdot x}+w_D\) be its complex total field. For a regular value \(0<r<1\) of \(|U|\) in \(E_D\), let \(W_D(r)\) count the connected contours of \(|U|=r\) on which \(U/|U|\) has nonzero winding. Each contour is counted once, regardless of orientation or winding magnitude. These contours are finitely many smooth circles. The level set is compact in \(E_D\) since \(U\) vanishes continuously on the compact physical wall and \(|U|\to1\) uniformly at infinity. Regular values accumulate at zero by Sard's theorem applied off the zeros.

**Chamber theorem.** If \(C\) is a bounded connected component of \(\{x\in E_D:U(x)\ne0\}\), there is a smooth simple loop \(\gamma\subset C\) with nonzero winding \(q\) of \(U\). For every regular \(0<r<\min_\gamma|U|\), there is a contour of \(|U|=r\) with nonzero winding in \(C\) on each side of \(\gamma\). On each side the sum of the absolute winding numbers of those contours is at least \(|q|\). In particular, if \(b(D)\) counts the bounded nonzero components, then
\[
                  W_D(r)\ \ge\ 2b(D)
\]
for every sufficiently small regular \(r\). The threshold may depend on the actual field.

The [conserved-current winding theorem](phase-obstruction.md) supplies a loop in \(C\) with nonzero winding. Its proof uses the two independent real quadratures of the prescribed traveling wave. If the phase had a real lift, testing the conserved current with a bounded increasing function of that lift, cut off near zeros, would force the phase to be constant. Unique continuation to the incident wave rules this out. To choose the loop simple, approximate it within \(C\) by a homotopic polygon in general position. Splitting its finitely many transverse crossings gives simple polygonal cycles whose winding numbers add to the original one. Round the corners of a cycle with nonzero winding inside \(C\) and orient it counterclockwise.

Extend \(U|_C\) by zero on all of \(\mathbb R^2\setminus C\), and call the result \(V\). It is continuous. At a frontier point in \(E_D\), any nonzero value would give a nonzero open ball joining that point to \(C\). On the physical wall the Dirichlet trace vanishes continuously. The closure of \(C\) is bounded. Hence \(\{|V|\ge r\}\) is a compact subset of \(C\) for every \(r>0\), and \(V\) is the smooth physical field on a neighborhood of that set. Its positive level curves are whole level curves of the physical field since each connected positive level lies in a single nonzero component.

Cut the compact superlevel \(\{|V|\ge r\}\) along \(\gamma\), retaining separately its portions on the bounded and unbounded Jordan sides. For regular \(r<\min_\gamma|U|\), both are compact smooth planar regions, possibly disconnected. Their boundaries consist of \(\gamma\) and the level circles on the corresponding side. On each region the one-form \(\operatorname{Im}(dU/U)\) is smooth and closed. Its integral along \(\gamma\) is \(2\pi q\). Stokes' theorem with the boundary orientations gives total winding \(-q\) on the level circles on the bounded side and \(+q\) on those on the unbounded side. The portion on the unbounded side of the Jordan curve is still compact inside \(C\). The bounded nonzero components are finite in number by the [Dirichlet chamber volume bound](finite-soft-fiber.md). Taking the minimum of one positive loop threshold per chamber proves the simultaneous count.

## The last pair and the full list

Suppose another admissible solid \(H\) produces the same full far field at the original \(k,d\), and has material outside \(D\). The filled union of the two solids encloses a bounded nonzero chamber of \(U_D\). Indeed, choose a nonzero fluid point of \(D\) inside open material of \(H\) lying outside \(D\). The common field vanishes on the filled union's frontier wherever it is in \(E_D\), by taking the Dirichlet trace of a frontier owner from the unbounded joint exterior. The chosen point's nonzero component cannot cross that frontier. Thus both winding contours in the theorem can be required to lie in the filled union and in \(E_D\). If the two solids are incomparable by inclusion, the same requirement holds for the other field. A sequence of regular levels decreasing to zero with \(W_D(r)\le1\) therefore forces every matching rival to be contained in \(D\).

If the full original-wave list has \(L\ge2\) members, the [comparison-path theorem](one-candidate-carries-a-finite-list-path.md) gives an inclusion-minimal member \(D_*\) with \(b(D_*)\ge\lceil\log_2 L\rceil\). Consequently
\[
          W_{D_*}(r)\ \ge\ 2\lceil\log_2 L\rceil
             \qquad\text{for every sufficiently small regular }r .
\]
This includes disconnected candidates. Evaluating \(W_D\) uses the specified candidate's physical field, obtainable by its direct problem. The measured far field fixes its exterior germ, and the fields need only agree in the unbounded joint exterior. The resulting counts require the candidate’s continuation into any bounded joint-fluid pockets. These necessary conditions leave open the existence of a distinct matching pair.

## An exact zero count using the same physical field

At any fixed regular \(0<r<1\), choose an orientation for each level circle and write \(m_j\) for its signed winding. Then
\[
 \min_{\psi\in C^\infty(\mathbb R^2;\mathbb R)}
       \#\{x\in E_D: U(x)=r e^{i\psi(x)}\}=\sum_j|m_j|.
\]
Only points on the candidate's amplitude level can solve the equation. The phase \(e^{i\psi}\) has winding zero on every circle. A circle map of degree \(m_j\ne0\) takes each value at least \(|m_j|\) times, by lifting its phase along one circuit and using the intermediate value theorem. For attainability choose a smooth oriented circle coordinate \(t\bmod 2\pi\). Prescribe \(Ue^{-i\psi}/r=e^{im_jt}\) on each circle with \(m_j\ne0\), and prescribe the constant \(-1\) on the others. Each prescribed correction \(e^{i\psi}\) has degree zero, hence a smooth real lift there. Extend the lifts on disjoint tubular neighborhoods, multiply by cutoffs equal to one on the circles, and add them to obtain one global smooth real \(\psi\).

In particular every fixed carrier \(e^{i\psi(x)}\), including the original incident plane, gives at least \(2b(D)\) distinct solutions at every sufficiently small regular \(r\). More generally, on each particular chamber the two-sided existence even holds at all sufficiently small nonzero complex offsets \(z\), including critical levels. The continuous zero extension \(Ve^{-i\psi}\) on the plane has winding \(q\) about \(z\) on \(\gamma\) whenever \(0<|z|<\min_\gamma|U|\). If the value \(z\) were omitted on the interior Jordan disk that winding would be zero by contraction. The same argument applies on the exterior disk in the sphere, setting \(Ve^{-i\psi}=0\) near infinity. Both attained values occur in \(C\). All these carriers are applied to the one physical solution after measurement.
