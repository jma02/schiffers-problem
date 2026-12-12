# Can more hidden components make two incident waves agree?

Fix a positive wavenumber and the Dirichlet condition. Let $W$ be a smooth bounded solid and $K\Subset W$ a nonempty finite union of smooth solids with disjoint closures. Assume both exteriors and the shell $\Omega=W\setminus\overline K$ are connected. The same argument works with a common fixed exterior array $A$ of disjoint pieces separated from $\overline W$. Write $S_D p$ for the outgoing correction to a regular incident field $p$ on $D$. Throughout this note an incident field can be local, defined on a ball containing both configurations. Its Dirichlet data determine the outgoing correction.

The proposed construction is to adjust the inner components and the outer boundary so that, for $\ell=1,2$,
$$
              S_{A\cup K}p_\ell=S_{A\cup W}p_\ell
                 \qquad\text{outside }\overline{A\cup W}.
$$
The open-input method would solve these equations for every nearby pair of regular inputs. This is stronger than solving them for just the two particular inputs that an array delivers.

## Experiment 1. Can all but a few of the controls be inside?

**No continuous local selection on an open set of input pairs can use a finite-dimensional family for either side of the gap.** Here finite-dimensional means shapes in a chart continuously parametrized with continuous inverse by a subset of a fixed $\mathbb R^s$. One may use arbitrarily many shape variables on the other side. Even a fixed nonzero second input $p_2$ and freely varying $p_1$ suffice for this obstruction. The selection is assumed continuous in ordinary $C^2$ boundary charts near a matching pair.

First, for fixed $K,W,A$, the linear map
$$
        f\longmapsto (S_{A\cup K}f-S_{A\cup W}f)_\infty
$$
has infinite rank on finite sums of traveling plane waves. Its kernel on that span injects into the complex Dirichlet eigenspace at $k^2$ on $\Omega$ by restriction of $f+S_{A\cup K}f$. Indeed Rellich's theorem supplies the zero outer trace, and a field zero throughout the shell would continue to zero in the smaller obstacle's exterior. No nonzero finite sum of distinct plane waves decays at infinity, by averaging the squared modulus on growing balls. The eigenspace is finite dimensional, so we can choose $r$ plane waves $f_1,\ldots,f_r$ with independent images for any $r$. Their images stay independent for all sufficiently close choices of both shapes, by continuity of scattering and the positive Gram determinant.

Vary $p_1$ by $\sum_{\ell=1}^r t_\ell f_\ell$ on a small real parameter ball, leaving $p_2$ fixed. If $W(t)=W(t')$, the corrections for the two smaller obstacles at $p_2$ agree in the far exterior. The smaller obstacles are close in one graph chart. One-wave local uniqueness gives $K(t)=K(t')$. In detail, the region between the graphs lies in a collar of arbitrarily small volume, the union is given by the maximum graph and has connected exterior, and a nonempty discrepancy would support a Dirichlet eigenfunction at $k^2$ there. The field is nontrivial by continuity from the reference solution. This last argument requires that the reference total for $p_2$ is nontrivial on the local fluid region, as holds for every nonzero regular input on a containing ball. Otherwise the outgoing correction would equal $-p_2$ on a surrounding annulus, giving an entire outgoing solution by gluing, hence zero. The thin-collar volume argument is the local uniqueness mechanism of [Stefanov and Uhlmann, Proposition 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf#page=2). The same proof with the sides exchanged shows that equality of $K$ forces equality of $W$.

Now subtract the two first-input equalities at these identical shapes. Independence of the chosen images gives $t=t'$. Thus each of $t\mapsto W(t)$ and $t\mapsto K(t)$ is injective on an open $r$-ball. For $r>s$ this contradicts invariance of domain after padding the parameter chart by $r-s$ zeros. In particular, the strategy of freely varying all the internal walls while fixing $W$, or restricting it to a finite Fourier series of fixed degree, fails even for a continuous selection.

## Experiment 2. Can one start the implicit function argument with dependent fields?

**At a differentiable open-input construction the four real fields $\Re u_1,\Im u_1,\Re u_2,\Im u_2$ must already be independent at the reference pair**, where $u_\ell=p_\ell+S_{A\cup K}p_\ell$ on the shell. This obstruction allows freely moving outer and inner boundaries.

Suppose $\Re(a_1u_1+a_2u_2)=0$ on the shell, for complex constants not both zero. Choose $j$ with $a_j\ne0$. Along any differentiable deformation preserving both matching equations, the fixed-coordinate derivatives satisfy
$$
     \dot u_\ell=-h\,\partial_\nu u_\ell\quad\text{on each wall of }\Omega
$$
with the same normal speed $h$ for the two fields. Use the same choice of normal in both factors. This follows by differentiating the zero boundary values, using the smaller obstacle's field also at the outer wall. Consequently $\Re(a_1\dot u_1+a_2\dot u_2)$ has zero trace on the entire fixed shell and belongs to its real eigenspace at $k^2$. This applies equally to a surjective linearized solve for arbitrary input variations with outgoing first variations of the corrections.

Take the input variations $\dot p_j=a_j^{-1}\exp(ik e\cdot x)$, $\dot p_{3-j}=0$, for infinitely many unit vectors $e$, no two antipodal. The resulting real eigenfunctions are independent. Indeed a dependence continues from the shell throughout the exterior of $A\cup K$, since the corrections and their fixed-coordinate derivatives solve the Helmholtz equation there. At infinity it would give a finite sum of distinct cosines tending to zero, since the differentiated corrections are outgoing. Averaging the square on balls forces all coefficients to vanish. This contradicts finite dimension.

For actual distinct plane waves one can also see independence directly. A vanishing real combination continues to the exterior, where its incident part must decay. For nonantipodal directions the plane-wave average suffices. For opposite directions the incident combination can be purely imaginary, but then the outgoing combination is purely imaginary as well, hence zero by the radiation condition and Rellich's theorem. The nonzero purely imaginary incident sum has zeros only in a discrete family of parallel hyperplanes and cannot vanish on the entire boundary of a bounded smooth obstacle.

## Experiment 3. Inserting very many small holes near the first circular construction

Any four independent real fields in the shell require at least five Dirichlet eigenvalues at or below $k^2$, counting multiplicities, since the first is simple. Even the weaker requirement of four suffices to rule out the whole first circular model with any internal perforations. In the plane if $W$ fits inside a disk of radius $R$ and $kR<j_{2,1}$, then the disk has at most three such eigenvalues (the first radial one and the angular pair of order one). Dirichlet domain monotonicity gives the same bound for the shell irrespective of the number, position, or sizes of the holes. The small-inner-radius, first-outer-zero model has $kb\to j_{1,1}<j_{2,1}$. This rules out that model with a uniform margin under small perturbations of its outer radius. Stronger disk bounds for physical plane waves are already available in [the project](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/two-wave-disk-bound-by-native-eigenfunction-products.md).

**What worked.** The fixed second illumination forces the controls on either side to encode arbitrarily many independent changes of the first. A rank-deficient reference cannot start the simultaneous implicit solve, even with arbitrarily many independently deformable interior walls.

**Where it stops.** The argument permits a larger chamber with a four-dimensional real eigenspace, independent reference fields, and unrestricted smooth shape variables on both sides. Failure of an open-input construction also leaves the possibility of specially correlated inputs made by a common array.
