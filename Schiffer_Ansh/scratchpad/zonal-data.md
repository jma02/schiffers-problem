# Recovering rotational symmetry from a single measured column

Assume the setup of Problem 1, $N\ge3$, $k>0$, one incident direction $d$, and either homogeneous boundary condition. Choose a point $c$ and coordinates centered at $c$. The corresponding normalized far field is $F_c(\omega)=e^{ikc\cdot(\omega-d)}F(\omega,d)$. Suppose $F_c$ depends only on $\omega\cdot d$. Then **every obstacle producing these data is invariant under all proper rotations about the line $c+\mathbb R d$**. The wavenumber and obstacle diameter are unrestricted.

## Experiment 1. Can the rival be forced to share an observed symmetry?

Translate $c$ to zero. Set $E=\mathbb R^N\setminus\overline D$ for any admissible competitor, and let $u$ be its total field. Write $Kx$ for the value at $x$ of an infinitesimal rotation, where $K$ is antisymmetric and $Kd=0$. Outside a sufficiently large centered ball, rotating the scattered field gives the same far field, hence the same scattered field by Rellich. The incident field is also unchanged. Thus $(Kx)\cdot\nabla u=0$ there. This differentiated identity continues throughout the connected $E$ by analyticity.

Off the axis use coordinates $z=x\cdot d$, $r=|x-zd|>0$, and an angular variable on $S^{N-2}$. The vectors $Kx$ span all angular directions. In an exterior coordinate box the field therefore depends only on $(z,r)$.

Let $p\in\partial D$ be off the axis and decompose its unit normal into meridional and angular parts. The meridional plane is spanned by $d$ and $(p-zd)/r$. If the normal has an angular part, some $Kp$ is transverse to the boundary. The field then extends through a small boundary neighborhood as an analytic function of $(z,r)$. In detail, choose an angular point on the exterior side of the local hypersurface, very close to $p$. In local angular coordinates choose the transverse coordinate along an angular flow; the boundary is its graph over all remaining variables. Fix its exterior-shifted value, and the other angular coordinates near those of $p$. Each nearby exterior point is joined to this fixed angular section at the same $(z,r)$ through the chart exterior by moving first to the shifted transverse value and then in the other angular coordinates. Shrink the chart so that the shifted section is above the entire graph. All angular derivatives vanish on the exterior side. Restriction to the section gives the desired analytic meridional extension. Also, the image of the boundary patch contains an open set in the two meridional coordinates by the graph description.

For Dirichlet data this extension vanishes throughout that open image, contrary to the nontrivial exterior field. Thus the normal is meridional wherever $r>0$.

For Neumann data we first need a property of a physical exterior field $u=a+ib$: at least one Cartesian component of $W=\nabla a\wedge\nabla b$ is nonzero somewhere in $E$. Indeed the far field of a nonempty hard obstacle is nonzero. Otherwise a support point in direction $d$ contradicts the Neumann trace of the unscattered plane wave. Choose $\omega\ne\pm d$ with $F_c(\omega)\ne0$. The outgoing gradient expansion at $x=R\omega$ gives, with $s=(N-1)/2$,

\[
 W(R\omega)=k^2 R^{-s}\operatorname{Im}
 (e^{ikR(1-\omega\cdot d)}F_c(\omega))\, d\wedge\omega+o(R^{-s}).
\]

An unbounded sequence of radii makes the coefficient of the leading bivector have modulus $k^2|F_c(\omega)|$. The gradient expansion follows by differentiating the outgoing Green representation on a fixed enclosing sphere. Thus $W$ cannot vanish on any open subset of $E$, by real analyticity.

If both normal projections are nonzero at a boundary point, they remain so nearby. The nonzero meridional projection is perpendicular to both meridional gradients $(a_z,a_r)$ and $(b_z,b_r)$ by the Neumann condition. Their determinant vanishes on the open meridional image, and $W$ then vanishes in an exterior open neighborhood. This is impossible. Consequently every off-axis normal is either purely angular or purely meridional. The angular case is both open and closed relative to the off-axis boundary because the continuous norm of the meridional projection takes only values zero and one there. On that angular part the fixed axial vector $d$ is tangent. Through any point in it the straight line in direction $d$ therefore follows the boundary by uniqueness for the tangent flow. It stays at the same positive radius, so it can never reach the axis. At any finite endpoint compactness and relative closedness would continue the line further. The whole unbounded line cannot lie on the compact boundary. This removes the angular case.

All infinitesimal rotations are now tangent to the boundary away from the axis, and vanish on the axis. Their flows preserve the compact boundary and each preserve the obstacle side, by continuity from the identity. Together they generate its full group of proper axial rotations. This proves the claim for both boundary conditions. The empty obstacle is immediate.

**What worked.** Continuation of infinitesimal rotation identities through the connected exterior only uses the measured column. For the hard case the nonparallel meridional gradients and boundedness remove two separate ways a boundary could break the symmetry.

**Where it stops.** The orbit group fixes the incident direction. Its rotations supply no new incidence directions. A general surface of revolution has an arbitrary meridian profile, and this argument does not determine that profile from one zonal column.

## Experiment 2. A ball against arbitrary competitors with two incident directions

Let the true obstacle be one ball centered at $c$, of any radius. At any $k>0$, two nonparallel incident directions distinguish it from every admissible competitor in $N\ge3$, for either boundary condition.

Each normalized column is zonal about its own axis through $c$, by covariance of the direct problem. Experiment 1 shows that the competitor is invariant under both stabilizer groups. Here is the generation argument. With origin $c$, choose $d_1=e_1$ and $d_2=\cos(t)e_1+\sin(t)e_2$ for $\sin(t)\ne0$. Infinitesimal rotations in $(e_i,e_j)$ with $2\le i<j$ are available from the first group. The second gives rotation in $(-\sin(t)e_1+\cos(t)e_2,e_j)$ for $j\ge3$. Linear combinations yield rotations in $(e_1,e_j)$, and the bracket with a rotation in $(e_2,e_j)$ supplies $(e_1,e_2)$. This exhausts the Lie algebra of $SO(N)$, which is connected. Thus the competitor is radial about $c$. A nonempty compact-boundary radial obstacle with connected exterior and the usual one-sided boundary charts must be a ball because a missing interval of radii below its outermost occupied radius would give a bounded exterior component.

Two centered balls of radii $a<b$ cannot agree even for one incident wave. On their intervening shell every spherical harmonic coefficient of the smaller ball's field satisfies the radial equation and homogeneous boundary data at both ends. The radial energy identity forces all degrees with $\ell(\ell+N-2)>k^2b^2$ to vanish identically. The regular and outgoing radial solutions have nonzero Wronskian on the exterior, and a plane wave has a nonzero regular component in arbitrarily high degrees, a contradiction.

**What worked.** The symmetry axes of two different columns force full rotational invariance of a rival of initially unrestricted shape. With one incident direction the same proof already identifies a true ball among competitors each known to possess some axis of revolution nonparallel to incidence. For the latter assertion use the competitor's volume centroid, fixed by its two rotation groups, as the common origin. It lies on both axes. The rival is then a ball centered on the incidence axis, and equality with the true ball fixes its center. Each ball's field continues through punctured space with a nonremovable singularity precisely at its own center, as proved in the scratchpad's partial-modes experiment.

**Where it stops.** Two parallel or antiparallel incident directions give the same rotational stabilizer. In $N=2$ these proper-rotation stabilizers are trivial, so this experiment supplies no planar statement.
