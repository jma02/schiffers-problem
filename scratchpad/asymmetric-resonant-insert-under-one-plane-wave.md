# A resonant insert with no Euclidean symmetry

A single traveling wave has two independent real quadratures in the open fluid. If its complex total field vanishes on the boundary of an extra solid, the two quadratures give independent real eigenfunctions inside. The earlier designs obtained this multiplicity by imposing tenfold symmetry on the insert. That same symmetry forced additional, incompatible resonances in the surrounding chamber. We can keep the multiplicity while removing the symmetry. [Obstruction for the symmetric design](rotated-chambers-and-a-silent-dipole-insert.md)

## An exact local family

Write the support function of a strictly convex curve, indexed by its outward normal angle, as
\[
 h(\theta)=1+\epsilon\left[\cos(3\theta)+0.7\cos(4\theta+\pi/4)\right]
                  +a\cos(2\theta)+b\sin(2\theta).
\]
Its Cartesian parametrization in complex notation is \(z=e^{i\theta}(h+ih')\). For small parameters \(h+h''>0\), so this is an analytic simple closed curve. For all sufficiently small real \(\epsilon\) there are real analytic functions \(a(\epsilon),b(\epsilon)=O(\epsilon^2)\) for which the interior second and third Dirichlet eigenvalues agree exactly. For every nonzero such \(\epsilon\) the domain has no nonidentity Euclidean symmetry.

Here is why two adjustments suffice. The disk's second eigenvalue is isolated from its first and fourth. Pull the Dirichlet form back to the fixed disk using a smooth extension of the boundary parametrization that equals the identity near the center and depends analytically on the three parameters. Its rank-two spectral projection varies analytically near the disk by the contour resolvent formula. Project an orthonormal real disk basis and orthonormalize in the pulled-back mass inner product. In this basis the two eigenvalues are the eigenvalues of a real symmetric analytic matrix \(M\). They agree precisely when \(M_{11}-M_{22}=2M_{12}=0\).

For a normal boundary speed \(f\), the derivative of the matrix at the disk is
\[
 M'_{ij}=-\int_{\partial B} f\,\partial_n u_i\,\partial_n u_j\,ds.
\]
This follows by differentiating the Dirichlet form and its mass term in the moving basis. Green's identity turns the domain derivative into the displayed boundary integral. The change of orthonormal basis contributes a commutator with the unperturbed scalar matrix, hence zero. The two disk dipoles have normal derivatives \(c\cos\theta,c\sin\theta\) with the same nonzero \(c\). Thus the derivative of the two splitting entries is \(-c^2(\int f\cos2\theta,\int f\sin2\theta)\). The derivatives in \((a,b)\) give an invertible diagonal matrix. The \(\epsilon\) derivative gives zero by Fourier orthogonality. The analytic implicit function theorem now gives the claimed branch and its zero first derivatives. A uniform dilation then prescribes any given positive resonant frequency. [Analytic dependence of Dirichlet eigenspaces](https://www.research.unipd.it/retrieve/e14fb267-93f1-3de1-e053-1705fe0ac030/lalamult.pdf) · [Hadamard formulas for multiple eigenvalues](https://arxiv.org/abs/2502.12670)

The missing first support harmonic fixes the Steiner point at the origin, so any isometry preserving the bounded domain fixes the origin. This can also be seen by integrating \(h(\theta)(\cos\theta,\sin\theta)\) over the circle: it transforms as a vector under orthogonal maps and gains \(\pi\) times the translation vector under translations. A rotation preserving the third and fourth harmonic must be the identity. A reflection about angle \(\alpha\) would require \(3\alpha\in\pi\mathbb Z\) and \(4\alpha+\pi/4\in\pi\mathbb Z\), which are incompatible. The adjustable second harmonic cannot affect either test.

## A physical test at a specified deformation

At \(\epsilon=0.01\), elimination of the regular Fourier–Bessel modes other than the dipoles gives \(k=3.83369477736046\), \(a=0.0000139752610263\), \(b=0.0000134538112851\). The two candidate eigenfunctions are normalized by fixing their two dipole coefficients to the identity. For angular cutoffs 12, 20, 30, and 42 the maximum trace of those two trial functions on 1,733 independent boundary samples was \(3.1\times10^{-6},2.7\times10^{-8},2.0\times10^{-10},5.8\times10^{-13}\), respectively. The domain is strictly convex with \(h+h''>0.8149\). The exact existence proof is local in \(\epsilon\); the displayed coefficients and their doublet at this specified value are numerical.

We scaled this insert by 1.0005190395895027 and placed it between the two disjoint surrounding solids from the six-harmonic experiment. The physical wave number is 3.8317059702665555 and the incident traveling plane wave has unit amplitude. Adding the filled oval produces a three-component rival. The two obstacles have connected exteriors with open channels to the measurement region. Using the original surrounding shapes and incidence 4.0615950441491835 radians, the 1,550- and 1,950-node solves gave wall RMS 0.044125 and 0.044118, respectively, and interior RMS 1.5064. The added solid changed the full complex far field by relative RMS 0.0008614 and 0.0008621 over 1,321 directions. Computing the difference directly and solving for the outgoing difference gave agreement within \(6\times10^{-14}\). These measurements do not exhibit identical far fields. [Geometry and solver](counterexample_asymmetric_resonant_insert.py)

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_asymmetric_resonant_insert.py --nodes 1050 1550 1950
~~~

Turning the insert by 0.7320740137339941 radians and refitting the two surrounding solids at fixed insert geometry reduced the ratio of wall to interior RMS to 0.01472. At 1,350, 1,700 and 2,150 nodes per solid the relative RMS differences between the two far-field patterns were 0.0007544, 0.0007505 and 0.0007498. The last mesh gives wall RMS 0.02303 and interior RMS 1.56544 at incidence angle 4.062443012426639. [Fixed surrounding shapes](counterexample_asymmetric_native_choice.json)

## A complex cusp rules out this fit at every incidence

This particular trial is rigorously excluded independently of spectral tuning. The argument applies throughout \(0.000012\le a,b\le0.000016\) at \(\epsilon=0.01\), any orientation and any scale between 1.0004 and 1.0006, if the surrounding material leaves the disk of radius 1.58 free. The checked design leaves a disk of radius greater than 1.5907 free. [Interval verifier](counterexample_asymmetric_cusp_certificate.py)

Write \(t=e^{i\theta}\), and treat the support function as its finite Laurent series \(h(t)=\sum_m h_m t^m\). Before scaling or rotating, the characteristic coordinates of the continued wall are
\[
 z(t)=\sum_m(1-m)h_m t^{m+1},\qquad
 w(t)=\sum_m(1+m)h_m t^{m-1}.
\]
Thus \(z'=\rho=h+h''\), \(w'=-\rho/t^2\), where the double prime on \(h\) denotes angular differentiation. At a simple zero \(t_0\ne0\) of \(\rho\), the curve has a cusp. Writing its displacement as \(v\tau^2+b_3\tau^3+O(\tau^4)\), \(\tau=t-t_0\), we have \(v_zv_w\ne0\) and \(\det(v,b_3)=\rho'(t_0)^2/(3t_0^3)\ne0\).

If a nontrivial analytic Helmholtz field vanishes on this cusp, its leading homogeneous term at the cusp must be harmonic, of the form \(H=A Z^m+B W^m\) for \(m\ge1\). Vanishing to order \(2m\) requires \(H(v)=0\), a simple direction because both coordinates of \(v\) are nonzero. Its differential has kernel spanned by \(v\). At order \(2m+1\) the coefficient is \(dH(v)b_3\ne0\). All higher homogeneous terms start at order \(2m+2\). Therefore an analytic Helmholtz zero set cannot contain this cusp.

The verifier isolates a simple root of \(t^4\rho\) in the complex disk of radius 0.0015 centered at \(1.91575-0.29570i\) using Rouché's theorem on its Taylor polynomial. It encloses the straight parameter path from \(t_0/|t_0|\) to that root in 512 interval steps. Throughout that path both projected moduli are below 1.563 after scaling. The true field has a single holomorphic extension on this entire bidisk: in the combined-layer representation every source lies farther away, and the two factors of its complexified squared distance each have a single logarithm there, chosen from their power series about the center. Hence a zero trace on the real oval would continue all the way to the prohibited cusp. The argument is independent of the incident angle or positive wave number. It concerns the displayed amplitude and verified coefficient box. The small-parameter existence theorem by itself imposes no such accessible cusp bound.

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_asymmetric_resonant_insert.py --record scratchpad/counterexample_asymmetric_native_choice.json --orientation 0.7320740137339941 --degree 42 --nodes 1350 1700 2150
python scratchpad/counterexample_asymmetric_cusp_certificate.py
~~~
